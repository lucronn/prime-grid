"""Charge all adaptive counter visits across the short cubic segments."""

from fractions import Fraction
from itertools import product
from flint import arb, ctx

from prime_norm_prefix import H
from prime_norm_window_sampler import D_EXP, PRIMARY, REPLAY, SQUARE
from prime_norm_window_sampler_bulk import START_BITS, WHEEL_BITS
from prime_norm_window_sampler_occupancy import EARLY, V_MIN, interval
from prime_norm_window_sampler_scalar import first_wrap
from prime_norm_window_sampler_stages import FIXED, ball
from prime_norm_window_sampler_thin import SLOWDOWN, comparison, errors, plan, rates, shifts


def steps(level, spacing):
    start = WHEEL_BITS
    while start < level:
        end = min(level, start+(start+spacing-1)//spacing)
        yield start, end
        start = end


def moments(bands, price):
    """Second moment of the true stopped charge and an off-site covariance bound."""
    two = arb(2)
    spent = mean = second = visits = late = arb(0)
    for start, end in bands:
        if start <= EARLY:
            visit = interval(start)[1]
        else:
            assert (1+two**-180)/(arb(V_MIN)*two.log()) < 36
            assert 2*start+16+30-START_BITS < -180
            visit = arb(36)/start
        charge = ball(FIXED)+(end-start)*price
        visits += visit
        mean += visit*charge
        second += visit*charge*(2*spent+charge)
        spent += charge
        if start > EARLY:
            late += visit*charge
    return visits, mean, second, late**2+two**-170*spent**2


def budget(level, segments, width, proofs, groups, table, shift):
    net = plan(level, segments, table, shift, width=width, proofs=proofs, groups=groups)
    count = width*segments
    speed = SLOWDOWN if proofs < 4 else 1
    left = 290*86400-10_800-120-Fraction(count, 1000)-Fraction(segments-1, 4)
    left -= (proofs*PRIMARY+REPLAY)*SQUARE*speed
    if proofs == 2:
        # Stress case. Charge the uncombined linear operations and a separate
        # initial pass, and drop all favorable signs from the pair term.
        p, spread, upper, lower = rates(level, table)
        baseline = comparison(width, spread, upper, lower)
        signed = comparison(width, spread, upper, lower, (p, count//groups, 8))
        assert baseline > signed
        net -= segments*(baseline-signed)
        linear = proofs*(4*(H-110_730_948-2)+D_EXP-3)+4*H-2
        left -= Fraction(linear, 1000)+Fraction(3*count, 100)
        print("stress case, unsigned comparison, remaining seconds", float(net), float(left))
    assert left > 0 and net > arb(".5")
    reserve = net-arb(".5")
    contraction = shift[0]
    inflation = (1+contraction)/(1-contraction)
    for spacing, modulus in ((1, 16), (2, 16), (4, 16), (8, 16), (16, 8)):
        bands = list(steps(level, spacing))
        wraps = count*sum(first_wrap(a, b, modulus) for a, b in bands)
        if wraps >= reserve:
            print("wrap budget exceeded", spacing, modulus, float(wraps))
            continue

        def price_check(microseconds):
            visits, mean, second, covariance = moments(bands, arb(microseconds)/10**6)
            variance = count*inflation*(second+(width-1)*covariance)
            margin = ball(left)-mean*count
            loss = variance/(variance+margin**2) if margin > 0 else arb(1)
            return net-wraps-loss, visits*count, mean*count, variance.sqrt(), loss

        low, high = 0, 4096
        assert price_check(high)[0] < arb(".5")
        while high-low > 1:
            middle = (low+high)//2
            if price_check(middle)[0] > arb(".5"):
                low = middle
            else:
                high = middle
        if not low:
            print("base cost exceeds budget", spacing, modulus)
            continue
        floor, visits, mean, deviation, loss = price_check(low)
        assert floor > arb(".5") > price_check(high)[0]
        print("spacing, modulus, bins, maximum whole us, wraps, visits, mean, SD, late, floor",
              spacing, modulus, len(bands), low, *map(float, (wraps, visits, mean, deviation, loss, floor)))
        if proofs == 2 and spacing == 4:
            target = price_check(250)
            print("two attempts at 250 us, net, visits, mean, SD, late", *map(float, target))


def controls():
    """Synthetic first-band, wrap and nested stopping-time identities."""
    passed = failures = forced = 0
    edges = (2, 4, 8, 16)
    for keep in product((0, 1), repeat=11):
        events = [v for v, flag in zip((3, 3, 3, 3, 5, 6, 7, 7, 9, 10, 12), keep) if flag]
        sums = [0]
        for v in events:
            sums.extend([s+v for s in sums if s+v <= edges[-1]])
        hits = [sum(a < s <= b for s in sums) for a, b in zip(edges, edges[1:])]
        cost = 0
        square = 0
        for i, hits_here in enumerate(hits):
            charge = (i+1)**2
            square += charge*(2*cost+charge)
            cost += charge
            if hits_here:
                actual = sum(edges[i] < v <= edges[i+1] for v in events)
                assert actual == hits_here
                break
        assert square == cost**2
        for modulus in (2, 3, 4, 8, 16):
            missed = bool(events) and all(c % modulus == 0 for c in hits)
            if missed:
                assert hits_here >= modulus
                failures += 1
            forced += int(any(c >= modulus for c in hits))
            passed += 1
    assert 0 < failures < forced
    print("band controls, missed, any overflow", passed, failures, forced)


if __name__ == "__main__":
    controls()
    with ctx.workprec(192):
        table, shift = errors(), shifts()
        for layout in ((31_000_000, 168, 65536, 4, 6),
                       (48_000_000, 256, 32768, 3, 4),
                       (70_000_000, 768, 16384, 2, 3)):
            budget(*layout, table, shift)
