"""Conditional price and continuous-depth check for the mixed 21-field grid."""

from contextlib import redirect_stdout
from decimal import Decimal as D, ROUND_CEILING, localcontext
from math import prod

from flint import arb, ctx, fmpz

import gfn_aligned_octet_quota as grid
from gfn_aligned_octet_price import V_RATES, terminal
from gfn_discovery_direct_budget import PREMIUM, fees
from gfn_discovery_direct_price import ARMS, price
from gfn_discovery_wide_grid import N, compare_grids, inventory
from structure import progression_primes


YEAR = grid.YEAR
BOUNDED = (D("112535.807783"), D("113653.136004"))
REFERENCE = 4_048_551_936
BEST = 4_005_036_032
_, MIXED_RATE, PLAIN_RATE = V_RATES


def terminal_cost(axes, live):
    """Use two five-leaf trees. The narrow axis alone finishes the sign."""
    weights = [int(D(str(rate))*10**6) for rate in grid.RATES]

    def axis_cost(row, finish):
        a, b, c, d, e = (q*q for q in sorted(row, reverse=True))
        # Each child exponent starts the opposite subtree. Check all leaves
        # independently via the existing recursive terminal calculation.
        schedule = [a*b*c*d*e, a*b, c*d*e, a, b, c, d*e, d, e]
        if finish:
            schedule.append(e)
        return sum(count*weight for exponent in schedule
                   for count, weight in zip(grid.power_cost(exponent), weights, strict=True))

    x, y = axes
    left = [axis_cost(row, True) for _, row in x]
    right = [axis_cost(row, False) for _, row in y]
    assert max(left) == terminal(x, True)*10**9
    assert max(right) == terminal(y, False)*10**9
    order = sorted(range(len(right)), key=right.__getitem__, reverse=True)
    worst = max(cost+next(right[j] for j in order if mask >> j & 1)
                for cost, mask in zip(left, live, strict=True) if mask)
    seconds = grid.carry.pool.upward(10+D(worst)/10**9)
    assert seconds == D("35.195518")
    return seconds


def replay_capacity(high):
    primes = progression_primes(2*N, (1 << 30)-1)[-23:]
    assert len(primes) == 23 and all(fmpz(q).is_prime() for q in primes)
    required = 2*N*(high+2**24)**2
    assert prod(primes[1:]) < required < prod(primes)
    assert high**20 < 2*3**4095 < (1 << 316)**21
    table = 4096*21*len(primes)*4
    print("Replay capacity bits, required, table bytes", prod(primes).bit_length(),
          required.bit_length(), table)


def overheads(phases, seconds, old):
    carry = grid.carry
    assert N == carry.SPAN
    for low, high, plain in phases.values():
        assert 316*N+carry.checks.PLAIN < low+plain <= high+plain < 318*N
        assert high < 313*N and plain > 2*N
    longest = max(high+plain for _, high, plain in phases.values())
    mixed = max(high for _, high, _ in phases.values())
    spans = (mixed+N-1)//N
    checks = carry.checks
    rates = (checks.interval(checks.MIXED, True)[0], checks.interval(checks.PLAIN, False)[0],
             checks.cap(checks.PLAIN, 2, 2, False, grid.RATES))
    previous = carry.pool.envelope("Control", rates, 310)
    current = carry.pool.envelope("Wide", rates, spans)
    assert previous.initial == D("18316.878550") and previous.repeat == current.repeat
    assert spans == 313 and current.initial == D("18334.708799")
    initial = old[1]+current.initial-previous.initial+3*(seconds-D("18.919517"))
    replay = carry.replay
    products = replay.ROWS+(mixed+replay.WIDTH-1)//replay.WIDTH
    confirm = 8225+D("1.10")*(longest*replay.SQUARE+products*replay.PRODUCT+3*seconds)
    fixed = 7200+100*YEAR+41*(3045904+3*seconds)+164*confirm
    fixed += PREMIUM*grid.RECOVERY.TERMINAL*3*seconds
    print("Terminal s, initial s, retry overhead s, replay products, replay s, fixed years",
          seconds, round(initial, 9), old[2], products, confirm, round(fixed/YEAR, 9))
    return initial, old[2], fixed


def continuous_floor(density, late_factor, shortest, initial, budget, *, waive_premium=False):
    """Minimize an optimistic analytic cost using an interval around its unique minimum."""
    # Required primaries >= -log(1 - score - debits) * (1/p - 1).
    # Price the shortest possible job using the faster rate for both phases.
    with ctx.workprec(192):
        rate = arb("1.781072417990198")*arb(str(density))/333192839
        assert abs(rate-arb(str(grid.PROBABILITY*density))) < arb("1e-50")
        exposure = -(arb(".5")-arb(str(grid.DEBIT))).log()
        step = arb(str(MIXED_RATE))*BEST/(REFERENCE*1000)
        job = arb(str(initial))+shortest*step
        if waive_premium:
            # The positive Bernstein gap forces more than 318*(exp(ONE)-1)
            # retry slots per primary, before the net positive adjustment.
            recovery = grid.RECOVERY
            assert 7*recovery.grid.SLOTS > 1 and recovery.MASS.adjustment+5000 >= 0
            assert 318*arb(str(recovery.pool.ONE)) > arb("1.9")
            minimum = (99_999_999*arb(10).log()/arb(2).log()).floor().unique_fmpz()+1
            assert minimum == 332_192_807
            rate = arb("1.781072417990198")*arb(str(density))/minimum
            job -= arb("22065.33442829159813891905")
            job += arb("1.9")*(4625+N*step)
        price_per_window = arb(str(grid.FEE*late_factor))
        scale = exposure*job
        ln2 = arb(2).log()

        def derivative(bits):
            return price_per_window*ln2*((bits-43)*ln2).exp()-scale/(rate*bits**2)

        lo, hi = arb(1), arb(100)
        assert derivative(lo) < 0 < derivative(hi)
        for _ in range(64):
            mid = (lo+hi)/2
            if derivative(mid) < 0:
                lo = mid
            else:
                assert derivative(mid) > 0
                hi = mid
        # Combine the smaller value of each summand across this bracket.
        work = scale*(1/(rate*hi)-1)
        late = price_per_window*(((lo-43)*ln2).exp()-(1 << 27))
        floor = (work+late)/YEAR
        assert floor > arb(str(budget))
        print("Late factor, waived premium, relaxed minimizing depth, lower T4-years",
              late_factor, waive_premium, round(float(lo), 9), round(float(floor), 6))


def study():
    axes, phases, masks, high = compare_grids(inventory())
    live = sum(map(int.bit_count, masks))
    replay_capacity(high)
    with redirect_stdout(None):
        old = fees()
    initial, retry, fixed = overheads(phases, terminal_cost(axes, masks), old)
    windows = int((D(2)**(grid.DEPTH-43)).to_integral_value(rounding=ROUND_CEILING))
    bits = 43+D(windows).ln()/D(2).ln()
    assert 2*N*(1 << 22) == 2**43 and grid.DEPTH <= bits < grid.DEPTH+D("1e-10")
    mean = D(".90")*32*live/bits
    screen = 2*grid.EARLY+(windows-(1 << 27))*grid.FEE/YEAR
    print("Windows, depth, assumed mean, screen years", windows, round(bits, 12),
          round(mean, 6), round(screen, 9))
    shortest = min(low+plain for low, _, plain in phases.values())
    amounts = {d: mixed*MIXED_RATE+plain*PLAIN_RATE for d, (_, mixed, plain) in phases.items()}
    assert max(amounts, key=amounts.get) == 2176 and PLAIN_RATE > MIXED_RATE
    moment = price.fourth_ceiling(price.LIVE)
    for (density, prior_jobs, target, split), bounded in zip(ARMS, BOUNDED, strict=True):
        jobs, starts = grid.quota(bits, density, live=live, mean=mean, target=target)
        main = (jobs*max(amounts.values())+PREMIUM*starts*N*PLAIN_RATE)/(1000*YEAR)
        other = (jobs*initial+starts*retry+fixed+3*86400)/YEAR+screen
        total = main+other
        trial = main*BEST/REFERENCE+other

        # Same rates on the eleven-field control with its own original windows and quotas.
        old_windows = (windows+1)//2
        old_bits = 44+D(old_windows).ln()/D(2).ln()
        prob = grid.PROBABILITY*density*old_bits
        net, repeats, _ = price.supply_score(prior_jobs, prob, moment)
        assert price.supply_score(prior_jobs-1, prob, moment)[0] < target <= net
        old_screen = grid.EARLY+(old_windows-(1 << 26))*grid.FEE/YEAR
        control = prior_jobs*(old[1]+(old[0]*MIXED_RATE+grid.PLAIN*PLAIN_RATE)/1000)
        control += repeats*(old[2]+PREMIUM*N*PLAIN_RATE/1000)+old[3]+3*86400
        control = control/YEAR+old_screen
        print("Density, eleven-field control, new years, best count transfer, % saved, speedup",
              density, round(control, 6), round(total, 6), round(trial, 6),
              round(100*(1-trial/bounded), 6), round(bounded/trial, 8))
        for name, budget in (("same depth", control), ("bounded", bounded), ("split", split)):
            assert trial > budget
            print(name, "required phase reduction %, gap after transfer",
                  round(100*(total-budget)/main, 6), round(trial-budget, 6))
        for factor in (D(1), D(".62")):
            continuous_floor(density, factor, shortest, initial, bounded)
        continuous_floor(density, D(".62"), shortest, initial, bounded, waive_premium=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all arithmetic checks")
    with localcontext() as context:
        context.prec = 60
        study()
