"""Continuous price bounds for the deeper-screen experiment, with arbitrary grant caps."""

from argparse import ArgumentParser
from bisect import bisect_right
from decimal import Decimal as D, localcontext
from hashlib import sha256
from math import floor
from pathlib import Path

from flint import arb, ctx

from gfn_family_four_depth import (
    BASE_WINDOWS, EARLY, RATES, RAW_MS, RESERVE, SETUP_MS, TARGET, YIELDS,
    check, decimal, order, primary, square, twist,
)


def service_units():
    """Source-level sensitivities only. Neither convention is a device measurement."""
    wave = Path(__file__).with_name("gfn_family_four_wave.cuh").read_text()
    for pattern in ("side = 2675", "seeds = 82, left = 77", "steps[1672]",
                    "left_transforms = 358, right_transforms = 341",
                    "step=reverse ? 0 : 3", "step<23"):
        assert pattern in wave
    multiplies = 82 + 77 + 1672
    squares = 82*20 + 77*23
    unit = 21*multiplies + 18*squares + 9*(358+341) + 6*2*2675
    double = unit + 18*multiplies + 15*squares
    assert (unit, double) == (138240, 222363)
    return unit, double


def prime_floor():
    """Uniform lower coefficient for late primes/window, conditional on cyclotomic GRH."""
    degree = 1 << 23
    log2 = arb(2).log()
    discriminant = 23*degree*log2

    def relative_error(bits):
        logx = bits*log2
        bound = (logx/(2*arb.pi())+2)*discriminant
        bound += degree*(logx**2/(8*arb.pi())+2+logx)
        return bound / arb(1 << bits).sqrt()

    assert EARLY << 46 == 1 << 72 and BASE_WINDOWS << 46 == 1 << 85
    loss = (8192*relative_error(85)+relative_error(72))/8191
    assert loss < arb(".00052")
    coefficient = arb(".99948")*(1 << 23)/log2
    print("Uniform relative error, lower passes/window times depth",
          loss.str(12), coefficient.str(12))
    return coefficient


def support(batches, pivot):
    """Affine support of the unrounded price staircase at the chosen slot."""
    used, paid = 0, 0
    line = None
    vertices = [(0, 0)]
    previous = 0
    for price, size in batches:
        # Independent Decimal rates were compared to exact prices to 1e-45 ms.
        rate = floor(price)-1
        assert 0 < rate and previous <= rate
        if used <= pivot < used+size:
            line = paid-used*rate, rate
        used += size
        paid += size*rate
        vertices.append((used, paid))
        previous = rate
    intercept, slope = line
    assert all(intercept+slope*n <= cost for n, cost in vertices)
    return intercept, slope


def charges(rate):
    """Lower integer coefficients in ms, paying for verification and retries."""
    def bill(jobs, grants):
        correction = D("1.05")*check.SPAN*check.audit.MIXED*(decimal(rate)-1)
        return check.audit.fees(jobs, grants, EARLY) + correction*grants

    fixed = bill(0, 0)
    job = bill(1, 0) - fixed
    grant = bill(0, 1) - fixed
    for n in (1_350_000, 1_475_276, 1_600_000):
        g = check.retry_count(n)
        assert abs(bill(n,g)-(fixed+job*n+grant*g)) < D("1e-30")
    return tuple(floor(v)-1 for v in (fixed, job, grant))


def non_screen(fees, line, density):
    """Return C, A such that the total before the late screen is >= C + A/b."""
    fixed, job, grant = fees
    intercept, slope = line
    mean = arb(".00622298")*arb("1.00000002")
    assert square.RECOVERY.pool.ONE == D(".00622298")
    assert square.grid.INFLATION == D("1.00000002")
    assert (square.RECOVERY.INTERVALS, square.RECOVERY.ATTEMPTS) == (318, 8)
    assert square.RECOVERY.MASS.pairs == 41
    p = 1-(-mean).exp()
    first = 318*mean**3/6 * sum(p**i for i in range(8))
    debit = D(".0030142203")
    coefficient = D("5.345470278820122e-9")
    assert square.grid.DEBIT >= debit and square.grid.PROBABILITY < coefficient
    hazard = -(1-arb(str(twist.TARGET + debit))/(1-first)).log()
    unit = job+slope+318*p*grant/(1-p)
    c = fixed+intercept+286*grant/(1-p)-unit*hazard
    a = unit*hazard/arb(str(coefficient*density))
    assert a > 0 and c+a/85 > order.ball(TARGET)
    return c, a


def bracket(derivative):
    """Bracket the unique negative-to-positive derivative change by bisection."""
    low, high = arb(85), arb(96)
    assert derivative(low) < 0 and derivative(high) > 0
    for _ in range(90):
        mid = (low+high)/2
        if derivative(mid) < 0:
            low = mid
        else:
            assert derivative(mid) > 0
            high = mid
    return low, high


def window_limit(c, a, *, by_depth=False):
    """Bound the mean charge per window, optionally times the depth in bits."""
    log2 = arb(2).log()
    available = order.ball(TARGET)-c

    def numerator(b):
        return available*b-a if by_depth else available-a/b

    def negative_slope(b):
        w = ((b-46)*log2).exp()
        slope = available if by_depth else a/b**2
        return numerator(b)*w*log2 - slope*(w-EARLY)

    low, high = bracket(negative_slope)
    minimum = numerator(low) / (((high-46)*log2).exp()-EARLY)
    maximum = numerator(high) / (((low-46)*log2).exp()-EARLY)
    assert minimum > order.ball(TARGET)*(96 if by_depth else 1)/((1 << 50)-EARLY)
    assert maximum-minimum < arb("1e-22")
    return low, maximum


def total_minimum(c, a, setup, products):
    """Minimize C + A/b + (setup + products/b) (2^(b-46) - EARLY)."""
    assert a-products*EARLY > 0
    log2 = arb(2).log()

    def derivative(b):
        w = ((b-46)*log2).exp()
        return (setup+products/b)*log2*w - (a+products*(w-EARLY))/b**2

    low, high = bracket(derivative)
    cost = c+a/low+(setup+products/low)*(((low-46)*log2).exp()-EARLY)
    # Tangent at the left endpoint underestimates the minimum.
    lower = cost + derivative(low)*(high-low)
    assert abs(lower-cost) < arb("1e-30")
    assert setup*((1 << 50)-EARLY) > lower
    return low, lower/primary.YEAR


def subdivision(batches, fees):
    """Bound the cheapest shallow list directly, omitting the first overload risk."""
    sizes, sums, rates = [0], [0], []
    for price, size in batches:
        rates.append(floor(price)-1)
        sums.append(sums[-1] + rates[-1]*size)
        sizes.append(sizes[-1] + size)
    assert sizes[-1] == 4_093_353
    fixed, primary_ms, grant_ms = fees
    risk = 1 - (-arb(".00622298")*arb("1.00000002")).exp()
    hazard = -(1-arb(".500089126765061")-arb(".0030142203")).log()
    unit = arb("5.345470278820122e-9")
    setup = arb("6.5697176108473734375")
    assert order.ball(SETUP_MS/64).overlaps(setup)
    target = arb("88826.38")*primary.YEAR
    intervals = [(arb(85), arb(96), 0)]
    leaves = max_depth = 0
    while intervals:
        left, right, depth = intervals.pop()
        n = hazard*(1/(unit*right)-1)
        index = bisect_right(sizes, int(n.floor().unique_fmpz()))-1
        direct = sums[index] + rates[index]*(n-sizes[index])
        grants = (318*risk*n+286)/(1-risk)
        windows = ((left-46)*arb(2).log()).exp() - EARLY
        bill = direct + fixed + n*primary_ms + grants*grant_ms + windows*setup
        if bill > target:
            leaves += 1
            max_depth = max(max_depth, depth)
        else:
            assert depth < 40
            middle = (left+right)/2
            intervals.extend(((left,middle,depth+1), (middle,right,depth+1)))
    print("Relaxed direct subdivision, leaves, depth, years above", leaves, max_depth,
          (target/primary.YEAR).str(12))


def run(paths):
    for path, expected in zip(paths[1:], order.RANKS, strict=True):
        assert sha256(path.read_bytes()).hexdigest() == expected
    counts, hits = check.audit.census(paths[0], paths[1:])
    hazard = max(check.audit.exposure(h.total())[0] for h in hits)
    passes = prime_floor()
    setup = order.ball(SETUP_MS/64)
    # A deliberately favorable hypothetical 40 SM device at 2 GHz.
    products = [passes*units*order.ball(RESERVE) for units in service_units()]
    work = [count/(40*64*2_000_000) for count in products]
    for rate in RATES:
        fees = charges(rate)
        ranked = check.ranked_classes(counts, decimal(rate))
        ordered, loss = check.audit.packing(ranked, counts, hits, hazard, check.audit.variance_rate(), True)
        assert loss == 10
        unlimited = [(price, counts[key]) for price,key in ranked]
        if rate == primary.RATIO:
            subdivision(unlimited, fees)
        for label, batches in (("frozen", ordered), ("shallow", unlimited)):
            line = support(batches, 1_480_000)
            for density in YIELDS:
                c, a = non_screen(fees, line, density)
                depth, ceiling = window_limit(c, a)
                speed = (setup+order.ball(RAW_MS*RESERVE))/ceiling
                free_depth, combined = window_limit(c, a, by_depth=True)
                throughput = [count/combined/10**9 for count in products]
                minima = [total_minimum(c, a, setup, ops) for ops in (arb(0), *work)]
                if rate == primary.RATIO:
                    assert ceiling < setup
                    assert minima[0][1] > order.ball(TARGET)/primary.YEAR
                if rate == RATES[1]:
                    assert minima[1][1] > order.ball(TARGET)/primary.YEAR
                print("Step, stock, yield, depth, ms ceiling, min acceleration",
                      float(rate), label, density, depth.str(12), ceiling.str(12), speed.str(12))
                print("Setup / unit / double with setup, bits and years",
                      *(v.str(13) for point in minima for v in point))
                print("Free setup: bits, minimum unit and double trillion units/s",
                      free_depth.str(12), *(v.str(12) for v in throughput))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the interval and price checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("paths", nargs=3, type=Path)
    with ctx.workprec(224), localcontext() as context:
        context.prec = 65
        run(parser.parse_args().paths)
