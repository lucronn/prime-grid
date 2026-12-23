"""Root-independent width and midpoint certificates for the retained GFN grid."""

from fractions import Fraction as F
from math import floor, isqrt, lcm, prod

from flint import ctx

from gfn_dither import center, nearest
from gfn_half_fold_check import folded_bound, raw_bounds
from gfn_midpoint_guard import EVENTS, ball, moments, positive_tail
from gfn_skip_layers import (
    CASES, FIELDS, GUARD, K, LARGE, N, ORDER, R, SMALL, SPAN_RISK,
    exponential_lower, layers, seeds,
)


LIMIT = R//2
CONTROL = FIELDS[:2]
RETAINED = seeds.LIMIT
STRIP = isqrt(isqrt(LARGE))
SLACK = F(1, 10**10)


def candidates():
    # Independent deterministic trial division for the small transform fields.
    primes = []
    for k in range(CONTROL[0]//ORDER, 2000, -1):
        q = k*ORDER+1
        if all(q % p for p in range(3, isqrt(q)+1, 2)):
            primes.append(q)
    assert tuple(primes[:11]) == FIELDS and len(primes) == 13
    return tuple(primes[2:])


def rounded(q, magnitude):
    return (LIMIT*q+magnitude*(q//2))//R


def plain_cap(q, adjust):
    """Exact maximum at endpoints of nonempty bins on each signed half."""
    peak = 0
    for sign, lo, hi in ((-1, -LIMIT, -1), (1, 0, LIMIT-1)):
        bias = K//2-sign*adjust
        assert 0 <= bias < K
        for d in range(-2, 3):
            left = max(lo, d*K-bias)
            right = min(hi, (d+1)*K-bias-1)
            if left <= right:
                peak = max(peak, abs(left-d*q), abs(right-d*q))
    return peak


def path(q, plain, inverse):
    """Inverse starts at depth 16 with the biased terminal outputs."""
    magnitude = q+2*((q+3)//4) if inverse else q
    peak = magnitude
    for index in range(16 if inverse else 18):
        correct = index % 2 == int(not inverse)
        magnitude = (plain if correct else magnitude)+rounded(q, magnitude)
        peak = max(peak, magnitude)
    return peak, magnitude


def ranges(fields):
    for q in CONTROL:
        delta = q-K
        common = plain_cap(q, 0)
        dynamic = plain_cap(q, delta)
        assert common == K//2+2*delta and dynamic == K//2+delta
        old = path(q, common, False)[0]
        revised = path(q, dynamic, False)[0]
        assert revised < LIMIT <= old
        print("Constant/sign-select bias forward peaks", q, old, revised)

    rows = []
    for i, q in enumerate(fields):
        assert (q-1) % ORDER == 0 and (q-1) % (8*ORDER) and q*(2-q) % R == 1
        assert max(q-K, 2*(K-q)) < q//4
        plain = K//2+2*abs(q-K)
        assert plain_cap(q, 0) <= plain
        forward, terminal = path(q, plain, False)
        folded = folded_bound(terminal, q)
        raw = max(raw_bounds(q, folded, 0xff))
        if i < 6:
            # A retained base is 16xy with both factors below q.
            assert q > K and q > 247389
            correction = rounded(q, plain)
            assert max(raw+plain, 2*correction) < LIMIT
            join = 3*plain
        else:
            join = raw+folded_bound(raw, q)
        inverse, final = path(q, plain, True)
        assert max(forward, join, inverse, *layers(q, True)) < LIMIT
        assert final < 2*q and 4*rounded(q, final) <= 3*q
        rows.append((forward, terminal, folded, raw, join, inverse, final-2*q))
    print("Forward, terminal, folded, raw, join, inverse, final excess",
          *map(max, zip(*rows, strict=True)))


def carry(fields):
    """Re-evaluate the even-basis carry with the sorted six-five partition."""
    first, second = fields[:6], fields[6:]
    s, t = prod(first), prod(second)
    high = RETAINED**4
    assert min(first) > max(second) and s > 2_000_000*high
    assert all((d << shift) % q for q in first for shift, d, _ in CASES.values())
    projections = []
    caps = [3*q//4 for q in fields]
    for group, factor in ((first, 2), (second, 1)):
        weights = [nearest(1 << 60, q) for q in group]
        assert max(caps)+max(weights) < LIMIT
        total = error = 0
        for q, weight in zip(group, weights, strict=True):
            total += (3*q//4)*weight
            error += (3*q//4)*abs(F(1, q)-F(weight, 1 << 60))
        assert total < 1 << 63
        projections.append(factor*error+F(1, 1 << 27))
    ex, ey = projections
    x, y = 9, F(15, 4)
    size = GUARD+F(x*(high+1), t)
    lift = floor(size+y)
    lift_error = ey+ex*high/t+(x+ex)/(1 << 23)+F(x, t)
    short_error = ey+F(1, 1 << 18)
    floor_error = (3*short_error*t/SMALL+(size+short_error)/(1 << 38)
                   +3*size*t/(SMALL*(SMALL-1)))
    assert GUARD+lift_error < 1 and floor_error < F(4907, 10**11)
    assert 3*(x+(GUARD*t+x)/SMALL)+floor_error < 28
    ratio = nearest(high << 22, t)
    rate = nearest(3*t << 37, SMALL)
    assert max((x+ex)*(1 << 27), (y+ey)*(1 << 27), (size+short_error)*(1 << 18),
               ratio, rate) < LIMIT
    assert LIMIT*(ratio+(1 << 22)) < 1 << 63 and LIMIT*rate+(1 << 55) < 1 << 63
    peaks = []
    for q in second:
        inverse = pow(s*(t//q), -1, q)
        weights = [center(2*R*R*(s//p)*inverse, q) for p in first]
        total = sum(abs(w)*cap for w, cap in zip(weights, caps[:6], strict=True))
        p = (total+LIMIT*q)//R
        numerator = 3*q//4+p*(1+q//2)
        v = (numerator+LIMIT*q)//R
        assert max(total, numerator) < 1 << 63 and p < LIMIT and 4*v <= 3*q
        peaks.append((p, v))
    mass = sum(caps[6:])+lift+2*28
    assert mass < R and all(mass*(q//2) < min(1 << 63, LIMIT*q) for q in fields)
    print("C/T limits, lift cap, lift and floor errors", SMALL/t, high/t, lift,
          float(lift_error), float(floor_error))
    print("Projection cap, v cap, emission mass", *map(max, zip(*peaks, strict=True)), mass)


def risk(product, base):
    count, fixed, mean, cap, variance = moments(14, False)
    threshold = GUARD*F(product, base**8)-fixed-N*mean-SLACK
    _, upper = positive_tail(count, cap, variance, threshold)
    return upper, threshold


def mode_bound(threshold):
    """Independent integer normalization about the binomial mode."""
    count, _, _, cap, variance = moments(14, False)
    low = variance/cap
    odds = low/cap
    a, b = odds.numerator, odds.denominator
    mode = (count+1)*a//(a+b)
    width = low+cap
    offset = mode*width-count*low-threshold+100
    scale = lcm(width.denominator, offset.denominator)
    x, step = int(offset*scale), int(width*scale)
    assert x < 0
    total = left = right = upper = 1 << 192
    weighted = 0
    for j in range(1, 5001):
        left = left*(mode-j+1)*b//((count-mode+j)*a)
        num, den = (count-mode-j+1)*a, (mode+j)*b
        right = right*num//den
        total += left+right
        upper = (upper*num+den-1)//den
        x += step
        if x > 0:
            weighted += upper*x*x
    # Ratios decrease above the mode. Bound every omitted mass by the
    # last upper value and every remaining square by the endpoint square.
    remaining = count-mode-5000
    assert x > 0 and num < den and remaining > 0
    weighted += remaining*upper*(x+remaining*step)**2
    return F(EVENTS*weighted, total*(100*scale)**2)


def guards(fields):
    product = prod(fields)
    assert STRIP**4 == LARGE and N*F(2*SMALL+1, SMALL**2) < SLACK
    assert EVENTS == 2*N*(N//2+683) and RETAINED == 896520550016
    bases = {key: d << shift for key, (shift, d, _) in CASES.items()}
    assert all(SMALL <= base**4 <= RETAINED**4 for base in bases.values())
    bases.update(retained=RETAINED, strip=STRIP)
    for name, base in bases.items():
        upper, threshold = risk(product, base)
        assert (upper < ball(SPAN_RISK)) == (base <= RETAINED)
        print(name, "ratio, positive-part bound", product/base**8, upper.str(12))
        if base == RETAINED:
            check = mode_bound(threshold)
            assert check < SPAN_RISK
            count, _, _, cap, variance = moments(14, False)
            exponent = threshold**2/(2*count*variance+2*cap*threshold/3)
            bernstein = EVENTS/exponential_lower(F(floor(10000*exponent), 10000), 150)
            assert bernstein > SPAN_RISK
            print("Independent positive-part and Bernstein", float(check), float(bernstein))
    low, high = RETAINED, STRIP
    while high > low+1:
        mid = (high+low)//2
        if risk(product, mid)[0] < ball(SPAN_RISK):
            low = mid
        else:
            high = mid
    assert risk(product, low)[0] < ball(SPAN_RISK) < risk(product, high)[0]
    print("Last passing integer base, next failing", low, high)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions for the range checks")
    fields = candidates()
    print("Field indices", [q//ORDER for q in fields])
    ranges(fields)
    carry(fields)
    with ctx.workprec(192):
        guards(fields)
