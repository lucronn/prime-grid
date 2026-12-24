"""Upper prices of adaptive selective extensions from the three-bit screen."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import ceil

from flint import arb, ctx

import gfn_family_four_filter_price as filters
import gfn_family_four_prune_price as trimming
from gfn_family_four_depth import check, decimal, primary, windows_at
from gfn_family_four_selective_graph24 import checks as graph_checks, coefficients, public_graph
from gfn_family_square_sign import interval_bound


height = filters.pilot.height
BASE = 1351
END = 1360
SIDE = 2675
SHORTEST, TALLEST = 332_193_014, 333_190_974
YEAR = 31_557_600_000
QUOTAS = {100: 1_547_383, 99: 1_563_021}
REFERENCE = {100: (F("92073.244"), F("92076.745")), 99: (F("92986.795"), F("92990.296"))}
TRIM_FIXED = 1-(1-trimming.M4)*SIDE/(SIDE-2448)


def small_exchanges():
    """Unequal base prices, three depth choices, substitutions and partial coverage."""
    cases = 0
    prices = (5, 7, 8, 10, 11)
    hazards = (2, 3, 2, 4, 3)
    increments = (0, 1, 3)
    order = sorted(range(len(prices)), key=lambda i: F(prices[i], hazards[i]))
    for k in range(1, 6):
        base = order[:k]
        target = sum(hazards[i] for i in base)
        cost = sum(prices[i] for i in base)
        ratio = F(prices[base[-1]], hazards[base[-1]])
        # Concave cumulative fee at x jobs, split 1 then 3 per unit.
        def fee(x):
            return 12*x-x*x if x else 0

        for n in range(1, k+1):
            for selected in combinations(range(5), n):
                for depths in product(range(3), repeat=n):
                    extra = sum(increments[j] for j in depths)
                    if sum(hazards[i] for i in selected)+extra < target:
                        continue
                    counts = [sum(j >= step for j in depths) for step in (1, 2)]
                    charged = F(fee(counts[0])+3*fee(counts[1]), 10)
                    actual = cost-sum(prices[i] for i in selected)-charged
                    optimistic = sum(ratio*increments[j]-F((0, 1, 4)[j]*fee(k), 10*k)
                                     for j in depths)
                    assert actual <= optimistic
                    assert optimistic <= k*max(ratio*increments[j]-F((0, 1, 4)[j]*fee(k), 10*k)
                                               for j in range(3))
                    cases += 1
    print("Finite exchanges", cases)


def width_floor(a, b, quota):
    """A rational lower support at every m in [0, quota]."""
    scale = 10**12
    root = ((arb(b*b+4*a*quota).sqrt()-b)/(2*a))*scale
    raw = int(root.floor().unique_fmpz())
    assert 0 < raw < scale
    assert a*raw**2+b*scale*raw <= quota*scale**2
    assert a*(raw+1)**2+b*scale*(raw+1) > quota*scale**2
    return F(raw, scale)


def unit_cap(live):
    """Bound charge per avoided primary, including the steepest grant increments."""
    with redirect_stdout(None):
        _, setup, interval = filters.warm.clocks(filters.warm.TRIAL.read_text())
        classes, _, _, _ = primary.order.even.census(live, depth=40)
        release = primary.reductions()
        costs = primary.full_prices(classes, release)
    keys = {key: count for _, key, count in costs}
    ranked = check.ranked_classes(keys, decimal(height.RATE))
    for (amount, key, _), (alternate, key2) in zip(costs, ranked, strict=True):
        b, top, s = key
        correction = min(release[beta, s] for beta in range(b, top//primary.SPAN+1))
        original = (amount+correction)*height.RATE/primary.RATIO-correction
        assert key == key2 and abs(decimal(original)-alternate) < D("1e-40")
    price = ceil(ranked[-1][0])
    assert (height.heights.height(live[0])+1, height.heights.height(live[-1])+1) == (
        SHORTEST, TALLEST)

    # Affine part of the quote before the one-second primary rounding.
    def fees(n, grants):
        restart = F("1.05")*grants
        raw = F(check.audit.MIXED)*check.SPAN*restart*(height.RATE-1)
        return (F(check.audit.fees(n, grants, 1 << 26))+raw+
                setup*(n+restart)+interval*(318*n+restart))

    fixed = fees(0, 0)
    # The fixed early bill includes a repeating Decimal ratio. Round the
    # differences upwards to a picosecond before using the affine bound.
    primary_fee = F(ceil((fees(1, 0)-fixed)*10**9), 10**9)
    retry_fee = F(ceil((fees(0, 1)-fixed)*10**9), 10**9)
    assert primary_fee > 0 and retry_fee > 0
    # The ceiling of the retry rule increases by at most two at each step.
    low = 1_500_000
    safe = arb("-.00622298").exp()
    p, z = 1-safe, -arb(".0005").log()
    deviation = ((z*(p+arb(1)/3))**2+2*z*p*(318*low+272)).sqrt()
    derivative = 318*p*(1+z/deviation)/safe
    assert 0 < derivative < 2
    base_quote = check.quote(1 << 26, D(0), decimal(height.RATE), lambda _: 0)
    for n in (low, *QUOTAS.values()):
        g = check.retry_count(n)
        assert g == primary.grants(n)
        padding = fixed+n*primary_fee+g*retry_fee-fees(n, g)
        assert 0 <= padding < F(1, 100)
        warm = setup*(n+F("1.05")*g)+interval*(318*n+F("1.05")*g)
        assert abs(decimal(fees(n, g)-warm)-base_quote(n)) < D("1e-35")
    cap = price+primary_fee+2*retry_fee
    print("Class cap ms, primary and grant fees ms, grant slope bound, days per drop",
          price, float(primary_fee), float(retry_fee), derivative.str(13), float(cap/86_400_000))
    return cap


@cache
def hazards(tick, yield_percent):
    w = windows_at(tick)
    _, ppm = height.sign_multiplier(w, True)
    bits = arb(w << 46).log()/arb(2).log()
    base = arb("1.7810724179901979")*(10**6-ppm)*yield_percent*bits/10**8
    rates = [-(1-base/b).log() for b in (TALLEST, SHORTEST)]
    for length, hazard in zip((TALLEST, SHORTEST), rates, strict=True):
        depth = 46+D(w).ln()/D(2).ln()
        probability = D("1.7810724179901979")*(10**6-ppm)*yield_percent*depth/(10**8*length)
        assert abs(hazard-arb(str(-(1-probability).ln()))) < arb("1e-50")
    return rates


def upper(value):
    return int(value.ceil().unique_fmpz())


def opportunity(yield_percent, quota, cap):
    """Bound extra log hazard on every individual height by its shortest-row value."""
    minimum, maximum = hazards(BASE, yield_percent)
    rows = {}
    previous = maximum
    for tick in range(BASE+1, END+1):
        low, high = hazards(tick, yield_percent)
        assert high > previous and low > minimum
        previous = high
        # Floor the two integer drop ceilings using directed arithmetic.
        same = int((quota*(1-maximum/high)).floor().unique_fmpz())
        any_height = int((quota*(1-minimum/high)).floor().unique_fmpz())
        assert quota-any_height >= 1_500_000
        # Round the entire cohort's maximum value up by at most one millisecond.
        bonus = upper(quota*arb(cap.numerator)/cap.denominator*(high-maximum)/minimum)
        print("Depth, same-height and arbitrary drops, gross value ceiling T4-years",
              tick/16, same, any_height, round(bonus/YEAR, 7))
        rows[tick] = bonus
    return rows


def incremental(screen):
    base_timed, base_setup = screen.charges(windows_at(BASE))
    assert windows_at(BASE) >= 5 << 36
    result = {}
    for tick in range(BASE+1, END+1):
        w = windows_at(tick)
        timed, setup = screen.charges(w)
        delta = w-windows_at(BASE)
        batches = (w+63)//64-(windows_at(BASE)+63)//64
        assert timed-base_timed == delta*screen.rates[-1]*F(25, 16)
        assert setup-base_setup == batches*screen.setup
        result[tick] = timed-base_timed, setup-base_setup
    return result


@cache
def sign_ranges():
    """Locate every change in the decreasing rounded sign error."""
    def ppm(w):
        error = interval_bound(w << 46, 1 << 23)
        return int((10**6*error).ceil().unique_fmpz())

    def replay(w):
        # The old independent majorant rounds log2(x) into 1/1024-bit
        # strips. Resolve the exact formula at the two sides of each jump.
        pi = D("3.1415926535897932384626433832795028841971693993751058209749445923078164")
        x = D(w << 46)
        u = x.ln()
        degree = 1 << 23
        disc = D(2).ln()*(48*degree+(159 << 21))
        intercept = disc/(2*pi)+2*disc/u+2*degree
        slope = degree/(4*pi)+4*degree/u**2
        start = intercept+slope*u+2*(1+1/u)*(intercept+slope*(u+2))
        error = start/x.sqrt()+(intercept+256*slope*D(2).ln())/(1 << 128)
        error += 2*degree/x+2*degree**2/(x-1-2*degree)
        assert abs(error*10**6-round(error*10**6)) > D("1e-40")
        return ceil(error*10**6)

    first = windows_at(BASE)
    last = windows_at(END)
    ranges = []
    while first <= last:
        value = ppm(first)
        lo, hi = first, last+1
        while lo+1 < hi:
            mid = (lo+hi)//2
            if ppm(mid) == value:
                lo = mid
            else:
                hi = mid
        assert replay(first) == replay(lo) == value
        assert hi > last or ppm(hi) < value
        ranges.append((first, lo, value))
        first = hi
    print("Sign ranges, first, last", len(ranges), ranges[0], ranges[-1])
    return ranges


def ball(value):
    return arb(value.numerator)/value.denominator


def continuous(yield_percent, cap, rate, setup):
    """Upper-bound every integer endpoint, including the sign jumps."""
    base = windows_at(BASE)
    minimum = hazards(BASE, yield_percent)[0]
    peak = hazards(END, yield_percent)[1]
    factor = ball(cap)*QUOTAS[yield_percent]*arb("1.7810724179901979")
    factor *= yield_percent*peak.exp()/(SHORTEST*minimum*10**8)
    log2 = arb(2).log()
    b0 = arb(base << 46).log()/log2
    initial = sign_ranges()[0][2]
    charge = ball(rate+setup/64)
    best = 0
    for left, right, ppm in sign_ranges():
        slope = factor*(10**6-ppm)/log2
        w = slope/charge
        if w < left:
            w = arb(left)
        elif w > right:
            w = arb(right)
        else:
            assert left <= w <= right
        gross = slope*(w/base).log()+factor*b0*(initial-ppm)
        best = max(best, upper(gross-charge*(w-base)+ball(setup)+1000))
    return best


def price(panel, quote, values, costs, width, fixed, y, cap, screen):
    timed_fraction = fixed+(1-fixed)*width
    # All tests at a common depth form a relaxation, even on a mixed path.
    gains = {t: values[t]-timed*timed_fraction-setup for t, (timed, setup) in costs.items()}
    best = max(gains, key=gains.get)
    # One second covers the only aggregate rounding difference in the primary bill.
    saving = max(F(0), gains[best]+1000)/YEAR
    tie = max((values[t]+1000-setup)/timed for t, (timed, setup) in costs.items())
    rate = screen.rates[-1]*F(25, 16)
    all_windows = continuous(y, cap, rate*timed_fraction, screen.setup)
    assert all_windows >= saving*YEAR
    print("Panel, width, fixed, fraction, best tick, years, all years, all %, tie",
          panel, round(float(width), 9), round(float(fixed), 8),
          round(float(timed_fraction), 9), best/16, round(float(saving), 7),
          round(all_windows/YEAR, 7), round(float(100*all_windows/(YEAR*quote)), 7),
          round(float(tie), 9))


def crossover(y, cap, quote, screen):
    """First millionth of full timed cost excluding a 0.1 percent net gain."""
    rate = screen.rates[-1]*F(25, 16)
    threshold = quote*YEAR/1000

    def excluded(tick):
        return continuous(y, cap, rate*tick/10**6, screen.setup) < threshold

    lo, hi = 1, 10**6
    assert not excluded(lo) and excluded(hi)
    while lo+1 < hi:
        mid = (lo+hi)//2
        if excluded(mid):
            hi = mid
        else:
            lo = mid
    assert not excluded(lo) and excluded(hi)
    print("First timed fraction ruling out 0.1%", hi/10**6)


def main():
    graph_checks()
    small_exchanges()
    board, live = public_graph()
    a, b = coefficients(board)
    cap = unit_cap(live)
    assert 0 < TRIM_FIXED < 1
    panels = []
    for i in (0, 1):
        with redirect_stdout(None):
            screen = filters.panel(i)["stratified"][1]
        panels.append((screen, incremental(screen)))
        print("Panel, final raw ms and setup ms", 8+i, float(screen.rates[-1]), float(screen.setup))
    for y, quota in QUOTAS.items():
        width = width_floor(a, b, quota)
        raw = width_floor(SIDE*SIDE, 0, quota)
        assert width > raw
        print("Yield, quota, grants, raw and centered widths", y, quota,
              check.retry_count(quota), float(raw), float(width))
        values = opportunity(y, quota, cap)
        for i, (screen, costs) in enumerate(panels):
            quote = REFERENCE[y][i]
            for rectangle, fixed in ((raw, 0), (width, 0), (width, TRIM_FIXED), (width, 1)):
                price(i+8, quote, values, costs, rectangle, fixed, y, cap, screen)
            crossover(y, cap, quote, screen)
            print("Free extension, T4-years", (values[END]+1000)/YEAR)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the checks")
    with ctx.workprec(256), localcontext(prec=74):
        main()
