"""Prove the signed midpoint carry budget by positive-part binomial comparison."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import floor

from flint import arb, ctx

from gfn_scale_projection import (
    COFACTORS, FIELDS, GUARD, LARGE, LIMITS, N, Q, SMALL, SPAN_RISK, TABLE,
    center, total_error, word_bounds,
)
from gfn_scale_projection_kernel import DENOMINATOR


CUSHION = 100
EVENTS = 2*N*(N//2+683)
LOW = 10953
HIGH = 21216


def midpoint(seed, bits):
    assert 0 <= seed < TABLE and 8 <= bits <= 13
    step = TABLE >> bits
    return seed//step*step+step//2


def swap(seed):
    return ((seed & 255) << 8) | (seed >> 8)


def moments(bits, paired):
    d = F(1, 1 << bits)
    mu = d/2+3*d*d
    second = F(1, 4)+d*d
    if not paired:
        return N//2, 2, mu, 2*(1+mu), 4*second**2
    # The two swap-related coordinates retain independent high bytes.
    # Only the product of two within-seed correlations enters the square.
    correlation = F(2, 256)+F(1, 256**2)
    cross = correlation**2+4*d*second
    return N//4, 8, mu, 4*(1+mu), 8*(second**2+cross)


def ball(x):
    return arb(x.numerator)/x.denominator


def positive_tail(count, cap, variance, threshold):
    """Enclose E[(S-T+100)_+²]/100² for the independent two-point majorant."""
    low = variance/cap
    scale = low+cap
    p = low/scale
    origin = threshold-CUSHION
    first = floor((origin+count*low)/scale)+1
    distance = first*scale-count*low-origin
    assert 0 < distance <= scale and count*p < first < count-512
    # Normalize the binomial mass at the first included index using
    # log-gamma enclosures. Subsequent ratios decrease monotonically.
    log_factor = arb(count+1).lgamma()-arb(first+1).lgamma()-arb(count-first+1).lgamma()
    initial = (log_factor+first*ball(p).log()+(count-first)*ball(1-p).log()).exp()
    odds = ball(p/(1-p))
    width, x = ball(scale), ball(distance)
    mass, weighted = initial, arb(0)
    for index in range(first, first+512):
        weighted += mass*x*x
        mass *= odds*(count-index)/(index+1)
        x += width
    j = first+512
    ratio = odds*(count-j)/(j+1)
    assert 0 < ratio < 1
    denom = 1-ratio
    remainder = mass*(x*x/denom+2*x*width*ratio/denom**2+
                      width**2*ratio*(1+ratio)/denom**3)
    return weighted*EVENTS/CUSHION**2, (weighted+remainder)*EVENTS/CUSHION**2


def risk(bits, paired, ratio):
    count, fixed, mean, cap, variance = moments(bits, paired)
    threshold = GUARD*ratio-fixed-N*mean-F(1, 10**10)
    return positive_tail(count, cap, variance, threshold)


def cutoff(bits, paired):
    # This is the first passing ratio for the specified comparison,
    # not a necessary condition for the arithmetic itself.
    left, right = LOW-1, HIGH
    budget = ball(SPAN_RISK)
    while left+1 < right:
        mid = (left+right)//2
        lower, upper = risk(bits, paired, mid)
        if upper < budget:
            right = mid
        else:
            assert lower > budget
            left = mid
    upper = risk(bits, paired, right)[1]
    assert upper < budget
    if left >= LOW:
        assert risk(bits, paired, left)[0] > budget
    return right, upper


def finite():
    # Exact midpoint thresholds, near-integer cases and corner limits.
    tested = 0
    for levels in (2, 4, 8, 16):
        unit = 4*levels
        possible = []
        for r in range(unit+1):
            # At a grid point the perturbation has strict magnitude < half a cell.
            outcomes = [tuple(sorted({r-unit*((2*(r+4*j+2)+e)//(2*unit))
                                      for e in (-3, 0, 3)})) for j in range(levels)]
            assert sum(len(row)>1 for row in outcomes) <= 1
            possible.append(outcomes)
        mu, second = F(1, 2*levels)+F(3, levels**2), F(1, 4)+F(1, levels**2)
        for x in possible:
            assert sum(max(a*a for a in u) for u in x) <= levels*unit**2*second
        for x, y, sign in product(possible, possible, (-1, 1)):
            values = [max(sign*a*b for a, b in product(u, v)) for u, v in product(x, y)]
            assert abs(sum(values)) <= levels**2*unit**2*mu
            assert sum(z*z for z in values) <= levels**2*unit**4*second**2
            tested += len(values)
    print("Finite signed pair outcomes", tested)


def geometry():
    # Test the physical seed partition and both high bytes exhaustively.
    assert N == 2**21 and N//2 == 2**20
    mask = N//2-1
    for k in (0, 1, mask-1, mask, mask+1, N-1):
        fixed = 0
        for i in range(N//2):
            j = (k-i) & (N-1)
            assert ((k-i-N//2) & (N-1)) == j ^ (N//2)
            assert (k-(j & mask)) & mask == i
        if k%2 == 0:
            for i in ((k & mask)//2, (k & mask)//2+N//4):
                assert (k-i) & mask == i
                fixed += 1
        assert fixed <= 2
    for bits in range(8, 14):
        counts = Counter(midpoint(x, bits) for x in range(TABLE))
        other = Counter(midpoint(swap(x), bits) for x in range(TABLE))
        assert other == counts and len(counts) == 1 << bits
        assert set(counts.values()) == {TABLE >> bits}
        assert min(counts) >= 4 and max(counts) <= TABLE-4
    assert len({(x >> 8, swap(x) >> 8) for x in range(TABLE)}) == TABLE
    # A common high byte would make the two ideal errors at r=1/2 identical.
    assert F(1, 4) > F(2, 256)+F(1, 256**2)
    print("Six paired midpoint alphabets and independent high bytes verified")


def check():
    relative = F(sum(t*abs(center(DENOMINATOR, q))*m for t, q, m in
                     zip(LIMITS, FIELDS, COFACTORS, strict=True)), DENOMINATOR*Q)
    assert LOW*LARGE**2 < Q < HIGH*SMALL**2
    word_bounds(DENOMINATOR, relative)
    assert total_error(DENOMINATOR, relative, HIGH) < F(4, TABLE)
    assert N*(F(2, SMALL)+F(1, SMALL**2)) < F(1, 10**10)
    count, fixed, mean, cap, variance = moments(13, False)
    t = GUARD*LOW-fixed-N*mean-F(1, 10**10)
    direct = arb(EVENTS)*ball(-t*t/(2*count*variance+2*cap*t/3)).exp()
    assert direct > ball(SPAN_RISK)
    print("Independent 13-bit direct Bernstein", direct.str(12))
    for paired in (False, True):
        for bits in range(13, 7, -1):
            required, upper = cutoff(bits, paired)
            print("paired", paired, "bits", bits, "ratio", required, "risk upper", upper.str(12))
            if bits == 13:
                assert required == LOW


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic assertions")
    with ctx.workprec(192):
        check()
    geometry()
    finite()
