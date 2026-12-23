"""Taylor certificates at zero and occupancy of the slopes k/(x(x+1))."""

from bisect import bisect_right
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb, gcd, isqrt, lcm, prod

from dyadic import N_BITS
from eta import SUPPLY
from overlap_check import factor
from structure import primes_through


LIMIT = 1 << 28
THRESHOLD = 64


def precision(size, common, bits=28):
    """Upper bound on log2 of (2^(v2(K)+1) K W)^2 without building K."""
    d, m = size//2, (size+1)//2
    t = (common & -common).bit_length()-1
    log_k = 2*d + m*common.bit_length()
    log_w = (d+2).bit_length() + size + (bits+1)*m
    return 2*(1+2*d+t*m+log_k+log_w)


def taylor_controls():
    """Check integer coefficient heights, valuations and the archimedean gap."""
    slopes = [Fraction(1+3*i, (i+1)*(i+2)) for i in range(10)]
    # Remove the repeated rational root and supply distinct slopes.
    slopes = sorted(set(slopes) | {Fraction(7, 5), Fraction(13, 7)})[:10]
    assert len(slopes) == 10
    count = 0
    for size in range(1, 11):
        d, m = size//2, (size+1)//2
        for subset in combinations(slopes, size):
            common = lcm(*(s.denominator for s in subset))
            scale = 4**d*common**m
            exponent = precision(size, common, 1) + 1
            x = 1 << exponent
            f = [Fraction(1)]
            for a in subset:
                f = [u+a*v for u, v in zip(f+[0], [0]+f)]
            series = [Fraction(1)]
            for i in range(1, d+1):
                series.append((f[i]-sum(series[j]*series[i-j] for j in range(1, i)))/2)
            coeffs = [scale*t for t in series]
            assert all(t.denominator == 1 for t in coeffs)
            diff = [scale**2*t for t in f]
            for i, a in enumerate(coeffs):
                for j, b in enumerate(coeffs):
                    diff[i+j] -= a*b
            assert all(a.denominator == 1 and abs(a) < x for a in diff)
            assert not any(diff[:d+1]) and any(diff[d+1:])
            y2 = scale**2*prod(1+t*x for t in subset)
            assert y2.denominator == 1
            y2 = y2.numerator
            p = int(sum(c*x**i for i, c in enumerate(coeffs)))
            assert (y2-p*p) % x**(d+1) == 0 and y2 != p*p
            assert isqrt(y2)**2 != y2
            assert (isqrt(y2)+1+abs(p))*2*(scale & -scale) < x**(d+1)
            count += 1
    assert (1+Fraction(1, 2)*8)*(1+Fraction(2, 4)*8) == 25
    print("Taylor subsets and a repeated slope", count)


def anchor_capacity(width, bound, threshold):
    """List exactly the slopes occurring more than threshold times.

    For b > width the divisor argument gives at most 64. For b <= width
    each represented residue mod b lifts to one x = 1 mod 3 in each 3b.
    """
    assert 1 <= width <= 65535 and threshold >= 64
    assert 3*5*7*11*13*17 > width
    primes = primes_through(isqrt(width))
    capacities = []
    for b in range(1, width+1):
        if b % 3 == 0:
            continue
        factors = factor(b, primes)
        if (1 << len(factors))*((width+3*b-1)//(3*b)) <= threshold:
            continue
        # Enumerate roots by splitting prime powers between x and x+1.
        divisors = [1]
        for p, e in factors:
            divisors += [v*p**e for v in divisors]
        values = []
        for v in divisors:
            u = b//v
            root = v*(-pow(v, -1, u) % u)
            start = root+b*((1-root)*pow(b, -1, 3) % 3)
            for x in range(start, width+1, 3*b):
                values.append(x*(x+1)//b)
        if len(values) <= threshold:
            continue
        values.sort()
        # c = 2 mod 3 and k = 1 mod 3 imply a = 2b mod 3.
        for a in range(2*b % 3, bound//values[threshold]+1, 3):
            if gcd(a, b) == 1:
                capacities.append(bisect_right(values, bound//a))
    return sorted(capacities, reverse=True)


def capacity_controls():
    # Reconstruct multiplicities directly by reducing each small fraction.
    for width in (255, 511, 1023):
        bound = 256
        slopes = Counter(Fraction(k, x*(x+1)) for x in range(1, width+1, 3)
                         for k in range(1, bound+1, 3))
        high = sorted((v for v in slopes.values() if v > THRESHOLD), reverse=True)
        assert high == anchor_capacity(width, bound, THRESHOLD)
    # Positive controls: directly count each denominator on this grid.
    width = 511
    bound = width*(width+1)
    high = anchor_capacity(width, bound, THRESHOLD)
    assert high and high[0] == 171
    direct = []
    for b in range(1, width+1):
        multiples = [x*(x+1)//b for x in range(1, width+1, 3) if x*(x+1) % b == 0]
        if len(multiples) > THRESHOLD:
            for a in range(1, bound//multiples[THRESHOLD]+1):
                if gcd(a, b) == 1:
                    direct.append(sum(a*t <= bound and a*t % 3 == 1 for t in multiples))
    assert high == sorted([v for v in direct if v > THRESHOLD], reverse=True)
    print("capacity grids, high list", 3, len(high), high[:10])


def weight_bound(h, common, subset, columns, weight):
    """Bound the number of equal-weight subsets with any one signature."""
    assert precision(2*subset, common) < N_BITS-2 and weight % 2
    distance = 2*subset+2
    gap = distance*columns-2*weight*(columns-weight)
    assert gap > 0
    assert comb(columns, weight)*gap > (1 << (h-1))*distance*columns
    return columns-1


def wide_anchors(width, common, h):
    """Bound all directions by subset counting and the busy ones by rank."""
    assert width == 65535
    assert comb(82085, 1757) <= 1 << (h-1) < comb(82086, 1757)
    total = weight_bound(h, common, 1757, 75279, 1801)
    twice_lcm = lcm(*range(1, (2*width+1)//3+1))
    twice = weight_bound(h, twice_lcm, 2631, 18640, 3171)
    thrice_lcm = lcm(*range(1, width//3+1))
    assert precision(10522, thrice_lcm) < N_BITS-2
    assert 3*10524 > 2*(h+2)
    thrice = h+1
    # Five or more hits force every prime power in b to be below U/6.
    restricted = lcm(*range(1, width//6+1))
    heavy_bits = precision(h+1, restricted)
    assert heavy_bits < N_BITS-2
    high = anchor_capacity(width, LIMIT, THRESHOLD)
    assert len(high) >= h
    tail = (total-h)+(twice-h)+2*(thrice-h)
    cap = sum(high[:h])+tail
    print("  occupancy layers, tail", total, twice, thrice, thrice, h, tail)
    print("  all, busy, busy bits, high sum, cap, max lift", total, h,
          heavy_bits, sum(high[:h]), cap, SUPPLY/(SUPPLY-cap))


def target():
    for width in (15, 63, 255, 1023, 4095, 16383, 32767, 65535):
        primes = primes_through(2*width)
        common = lcm(*range(1, width+2))
        r = bisect_right(primes, width+1)-3
        h = len(primes)-4
        max_pivot = max((width+2)//3, 2*((width+8)//9))
        full = precision(width*(r+1), common)
        short = precision(min(127, width)*(r+1), common)
        single = precision(h+1, common)
        print("width, L bits, rank, pivot count, full/short/single bits",
              width, common.bit_length(), r, r*max_pivot, full, short, single)
        # All positive shifts, including the two classes with 3 dividing c.
        if precision(h+2, common) < N_BITS-2:
            # A singleton for one slope forces a fixed squarefree kernel of c.
            # Distinct terms of that Pell sequence increase by a factor > 5.
            pell = 0
            while 5**(pell+1) < 4*width+2:
                pell += 1
            two_hits = ((h+1)*max_pivot + h*pell)//2
            print("  cap from two positive shifts or singleton", two_hits)
        # At most h distinct eligible anchors when the full rank test fits.
        if single < N_BITS-2:
            high = anchor_capacity(width, LIMIT, THRESHOLD)
            cap = sum(high[:h])+max(0, h-len(high))*min(THRESHOLD, (width+2)//3)
            print("  anchors, above 64, cap, max lift", h, len(high), cap,
                  SUPPLY/(SUPPLY-cap))
        else:
            wide_anchors(width, common, h)


if __name__ == "__main__":
    taylor_controls()
    capacity_controls()
    target()
