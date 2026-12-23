"""Price a single-family quota on the existing sampled ranks and bound tuning gains."""

from contextlib import redirect_stdout
from decimal import Decimal as D, ROUND_CEILING, ROUND_FLOOR, localcontext
from itertools import combinations_with_replacement

from flint import arb, ctx

from gfn_discovery_grid_breakeven import CACHED, SETUP
from gfn_discovery_group_audit import years
from gfn_discovery_parity_tariff import EARLY, MARGIN, MAX_WINDOWS, YEAR
from gfn_discovery_rate42 import score_curve
from gfn_discovery_resident_price import PREFIXES, STEPS, WINDOWS, blocks, prefix


FAMILY = blocks.RECOVERY.DEBIT
GRID = blocks.depth.GRID


def crossing(density, target, refund):
    """Start at the necessary gross count. No monotonicity of the net score is needed."""
    rate = GRID.PROBABILITY*blocks.depth.depth(WINDOWS)
    miss = 1-rate*density
    debit = GRID.DEBIT-refund
    required = target+debit
    minimum = int(((1-required).ln()/miss.ln()).to_integral_value(rounding=ROUND_CEILING))
    assert 1-miss**(minimum-1) < required <= 1-miss**minimum
    for n in range(minimum, minimum+256):
        score, grants = blocks.delivery(n, density, WINDOWS)
        if score+refund >= target:
            prior = blocks.delivery(n-1, density, WINDOWS)[0]+refund
            assert prior < target <= score+refund
            # Recompute the net result as a weighted sum over success prefixes.
            assert abs(score_curve(n, rate)(density)-score) < D("1e-48")
            print("Gross floor, jobs, grants, adjacent scores", minimum, n, grants,
                  round(prior, 16), round(score+refund, 16))
            return n, grants, score+refund
    raise ArithmeticError("No feasible count near the gross floor")


def trim(original, n):
    """Retain every rank used, including the original final rank if still needed."""
    assert 0 < n <= original
    selected = []
    filled = last = 0
    for cap, rank in prefix.limits(original):
        slots = min(n-filled, cap)
        assert rank-last >= slots
        selected.append((slots, rank))
        filled += slots
        assert 12*rank >= 25*(filled+blocks.MARGIN)
        last = rank
        if filled == n:
            break
    assert len(selected) == (n+blocks.BLOCK-1)//blocks.BLOCK and filled == n
    return selected


def check_sums(keys, limits):
    """Disjoint blocks allow an independent forward sum using arbitrary-precision ints."""
    expected = blocks.ceilings(keys, limits)
    separate = sum(cap*int(keys[end-1]) for cap, end in limits)
    distinct = sum(sum(map(int, keys[end-cap:end])) for cap, end in limits)
    assert expected == (separate, distinct)
    return expected


def funding(density, original, plan, keys):
    n, grants, score = plan
    limits = trim(original, n)
    sums = check_sums(keys, limits)
    if n == original:
        assert sums == PREFIXES[density][:2]
    work = tuple(blocks.amount(total, n) for total in sums)
    prices = prefix.costs(density, WINDOWS, n, grants, score, work, True)
    # Independently expanded integration charges in seconds, including all six days.
    timed = (WINDOWS-EARLY)*CACHED*MARGIN**2/YEAR
    check = tuple(y+timed*extra for y in years(n, grants, work[1]) for extra in (0, MARGIN-1))
    assert max(abs(x-y) for x, y in zip(prices, check, strict=True)) < D("1e-44")
    if n == original:
        assert round(prices[0], 6) == PREFIXES[density][2]
    print("Last capacity/rank, sums", limits[-1], *sums)
    print("Base, screen stress, arithmetic stress, both", *(round(t, 9) for t in prices))
    return prices


def integration(jobs, grants, key_total, slow):
    """Integration branch in years, before additional windows and batch setup."""
    case = blocks.depth.budget(D(1), jobs, grants, EARLY, prefix.FEES)
    amount = blocks.amount(key_total, jobs)
    return blocks.bill(case, (amount, amount), STEPS, extra=True, slowdown=slow)[1]+D(2*86400)/YEAR


def tangent(keys, n, slow):
    """Affine minorant from the sum of the cheapest n keys, supporting every count."""
    slope = int(keys[n-1])
    base = blocks.sum_keys(keys[:n])-slope*n
    fixed = integration(0, 0, base, slow)
    job = integration(1, 0, base+slope, slow)-fixed
    grant = integration(0, 1, base, slow)-fixed
    assert job > 0 and grant > 0
    for count in (0, n-1, n, n+1, len(keys)):
        total = blocks.sum_keys(keys[:count])
        assert total >= base+slope*count
        assert abs(fixed+count*job+2*count*grant-
                   integration(count, 2*count, base+slope*count, slow)) < D("1e-46")
    return fixed, job, grant


def down(x):
    """Lower endpoint with a further unit of slack after rounding."""
    unit = D("1e-34")
    return arb(str(x.quantize(unit, rounding=ROUND_FLOOR)-unit))


def lower(coefficients, density, target, refund, stress):
    """Continuous depth lower bound for the current tariff and incident certificate."""
    fixed, job, grant = map(down, coefficients)
    window = down((CACHED*MARGIN**2*stress+SETUP/64)/YEAR)
    mean = arb(".00622298")*arb("1.00000002")
    alarm = 1-(-mean).exp()
    first = 318*mean**3/6*sum(alarm**i for i in range(8))
    exposure = -(1-(down(target)+arb(str(GRID.DEBIT-refund)))/(1-first)).log()
    assert GRID.PROBABILITY < D("5.345470278820122e-9")
    rate = arb("5.345470278820122e-9")*arb(str(density))
    unit = job+grant*318*alarm/(1-alarm)
    a = unit*exposure/rate
    c = fixed+286*grant/(1-alarm)-window*EARLY-unit*exposure
    log2 = arb(2).log()

    def value(bits):
        cost = window*((bits-44)*log2).exp()
        return c+a/bits+cost, cost*log2-a/bits**2

    low = arb(70)
    high = 44+arb(MAX_WINDOWS).log()/log2
    assert value(low)[1] < 0
    if value(high)[1] < 0:
        low = high
    else:
        for _ in range(90):
            mid = (low+high)/2
            slope = value(mid)[1]
            if slope < 0:
                low = mid
            else:
                assert slope > 0
                high = mid
    cost, slope = value(low)
    floor = cost+slope*(high-low)
    assert slope < 0 and abs(cost-floor) < arb("1e-37")
    current = value(44+arb(WINDOWS).log()/log2)[0]
    assert current >= floor
    return low, floor, current


def check_minimum(price, key_base, density, target, refund, slow, stress, bits, floor):
    """Solve the continuous problem in window units by Newton iteration."""
    mean = D(".00622298")*D("1.00000002")
    incident = 1-(-mean).exp()
    risk = D(318)*mean**3*(1-incident**8)/(6*(1-incident))
    exposure = -((1-risk-target-GRID.DEBIT+refund)/(1-risk)).ln()
    multiplier = exposure/(D("5.345470278820122e-9")*density)
    fee = CACHED*MARGIN**2*stress+SETUP/64
    late = WINDOWS-EARLY
    remove = late*CACHED*MARGIN**2+((late+63)//64)*SETUP

    def charge(count):
        grants = (318*count+286)*mean.exp()-318*count
        work = D("5.451383687508")*332_000_000*count+(key_base+price*count)/D(10**12)
        return years(count, grants, work)[int(slow > 1)]*YEAR-remove

    slope = charge(1)-charge(0)
    log2 = D(2).ln()
    windows = D(WINDOWS)
    for _ in range(12):
        depth = 44+windows.ln()/log2
        residual = windows*depth**2-slope*multiplier/(fee*log2)
        windows -= residual/(depth**2+2*depth/log2)
    assert windows > EARLY
    windows = min(windows, D(MAX_WINDOWS))
    depth = 44+windows.ln()/log2
    budget = (charge(multiplier/depth-exposure)+fee*(windows-EARLY))/YEAR
    assert abs(bits-arb(str(depth))) < arb("1e-20")
    assert abs(floor-arb(str(budget))) < arb("1e-11")


def compare(keys, density, target, refund, plan, prices):
    n = plan[0]
    price = int(keys[n-1])
    key_base = sum(map(int, keys[:n]))-n*price
    slopes = {slow: tangent(keys, n, slow) for slow in (D(1), D("1.05"))}
    for i, actual in enumerate(prices):
        slow = D("1.05") if i >= 2 else D(1)
        stress = MARGIN if i % 2 else D(1)
        bits, floor, current = lower(slopes[slow], density, target, refund, stress)
        check_minimum(price, key_base, density, target, refund, slow, stress, bits, floor)
        assert floor <= current < arb(str(actual))
        remaining = arb(str(actual))-floor
        print("Stress, depth, floor, room overall, room at fixed depth", i,
              *(x.str(16, radius=False) for x in (bits, floor, remaining, arb(str(actual))-current)))


def controls():
    tests = 0
    for keys in combinations_with_replacement((1, 3, 6, 7), 7):
        for n, slope in enumerate(keys, 1):
            for count in range(8):
                assert sum(keys[:count]) >= sum(keys[:n])+(count-n)*slope
                tests += 1
    assert GRID.DEBIT == 2*FAMILY-D(".001")+D(".0000100203")
    assert blocks.RECOVERY.MASS.pairs == 41 and blocks.RECOVERY.ATTEMPTS == 8
    assert blocks.RECOVERY.INTERVALS == 318 and GRID.INFLATION == D("1.00000002")
    assert blocks.RECOVERY.pool.ONE == D(".00622298")
    print("Tied and distinct support checks", tests)


def main():
    controls()
    with redirect_stdout(None):
        keys = prefix.inventory()[-1]
    assert len(keys) == prefix.SIZE42 and keys[0] > 0 and (keys[1:] >= keys[:-1]).all()
    for density in PREFIXES:
        n, grants = prefix.CASES[density][:2]
        target, starts = blocks.delivery(n, density, WINDOWS)
        assert grants == starts
        print("Density, target", density, round(target, 16))
        for refund in (D(0), FAMILY):
            print("Execution allowance removed", refund)
            plan = crossing(density, target, refund)
            prices = funding(density, n, plan, keys)
            compare(keys, density, target, refund, plan, prices)
            if not refund:
                assert plan == (n, grants, target)
                old = prices
            else:
                savings = [a-b for a, b in zip(old, prices, strict=True)]
                print("Years saved", *(round(y, 8) for y in savings))
                print("Base reduction %, ratio", round(100*savings[0]/old[0], 8), round(old[0]/prices[0], 9))
        # At the old quota solve for the yield shock offsetting one family allowance.
        curve = score_curve(n, GRID.PROBABILITY*blocks.depth.depth(WINDOWS))
        low, high = D(".98"), D(1)
        for _ in range(60):
            mid = (low+high)/2
            if curve(density*mid)+FAMILY < target:
                low = mid
            else:
                high = mid
        assert curve(density*low)+FAMILY < target <= curve(density*high)+FAMILY
        print("Critical relative yield", round(high, 14))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the price and coverage checks")
    with localcontext() as decimal, ctx.workprec(256):
        decimal.prec = 65
        main()
