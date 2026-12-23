"""Recover all labels on a supplied row of the exact dyadic norm product."""

from collections import Counter
from itertools import product
from math import gcd, isqrt, prod
from random import Random

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle import addresses
from pell import floor_sum


def simple_roots(a, b, c, bits):
    """Lift only unit-derivative or odd-square roots in the small replays."""
    roots = [0]
    for j in range(bits):
        step = 1 << j
        roots = [u for r in roots for u in (r, r+step)
                 if (a*u*u+b*u+c) % (2*step) == 0]
        assert len(roots) <= 4
    return roots


def quadratic(a, b, c, bits, count):
    """Roots in [0, count) for a primitive quadratic at the stated precision."""
    assert (a | b) & 1 and count**2 < 1 << bits
    if b & 1:
        return sorted(r for r in simple_roots(a, b, c, bits) if r < count)
    half = b//2
    value = (half*half-a*c) % (1 << bits)
    if value:
        valuation = (value & -value).bit_length()-1
        if valuation % 2:
            return []
        shift = valuation//2
        roots = [r << shift for r in simple_roots(1, 0, -(value >> valuation), bits-valuation)]
        modulus = 1 << (bits-shift)
    else:
        roots = [0]
        modulus = 1 << ((bits+1)//2)
    inverse = pow(a, -1, modulus)
    found = sorted({(r-half)*inverse % modulus for r in roots})
    return [r for r in found if r < count]


def clip_line(start, slope, bound, last):
    """Intersect 0..last with 0 <= start+slope*j <= bound."""
    if not slope:
        return (0, last) if 0 <= start <= bound else (1, 0)
    if slope < 0:
        return clip_line(bound-start, -slope, bound, last)
    return max(0, -(start//slope)), min(last, (bound-start)//slope)


def low_line(a, b, height, cap, size, stats):
    """Return start index, first offset, index step, offset step and count."""
    scale = 32*size*size
    assert scale*cap < height
    x, rx = divmod(scale*a, height)
    y, ry = divmod(scale*b, height)

    def prefix(n):
        return floor_sum(n, scale, -y, -x)-floor_sum(n, scale, -y, -x-size-1)

    def at(rank):
        lo, hi = 0, size
        while lo+1 < hi:
            mid = (lo+hi)//2
            if prefix(mid) < rank:
                lo = mid
            else:
                hi = mid
        return lo

    def point(rank):
        j = at(rank)
        z = (-x-y*j) % scale
        value, rem = divmod(height*z-rx-ry*j, scale)
        assert not rem
        return j, value

    count = prefix(size)
    stats["short hits"] += count
    if not count:
        return None
    j, value = point(1)
    if count == 1:
        return (j, value, 0, 0, 1) if 0 <= value <= cap else None
    k, other = point(2)
    step, delta = k-j, other-value
    lo, hi = clip_line(value, delta, cap, count-1)
    if lo > hi:
        return None
    return j+lo*step, value+lo*delta, step, delta, hi-lo+1


def partners(base, k, d, primes, lows, fixed, unknown, stats):
    """The unknown coefficient is 3 for y, 4 for x. Replay includes a full low oracle."""
    p = prod(primes)
    shared = 1 << (d+1)
    period = 8 << (2*k)
    cap = lows[-1]//shared
    fixed_term = (7-unknown)*fixed*fixed
    binary = 2 if unknown == 4 else 0
    precision = d+1-binary
    residual, rem = divmod(base-fixed_term, 1 << binary)
    if rem:
        return []
    root_square = residual*pow(unknown >> binary, -1, 1 << precision) % (1 << precision)
    if root_square % 8 != 1:
        return []
    stride = 1 << (precision-1)
    roots = simple_roots(1, 0, -root_square, precision)
    root = min(v % stride for v in roots)
    assert {v % stride for v in roots} == {root, stride-root}
    limit = 1 << (k-int(unknown == 4))
    start = root+stride*((-limit-root)//stride+1)
    size = 2*limit//stride
    assert -limit < start and start+(size-1)*stride < limit
    a, rem = divmod(p*(fixed_term+unknown*start**2-base), shared)
    assert not rem
    b = 2*p*unknown*start*stride//shared
    c = p*unknown*stride**2//shared
    height = c & -c
    high_mod = period//(shared*height)
    assert b % 2 and high_mod == 2*size*size
    line = low_line(a, b, height, cap, size, stats)
    truth = [(j, (-a-b*j) % height) for j in range(size) if (-a-b*j) % height <= cap]
    assert truth == expand(line)
    stats["rows"] += 1
    stats["low accepted"] += len(truth)
    stats["long low lines"] += len(truth) > 2
    if not line:
        return []
    j, u, step, delta, count = line
    if count == 1:
        candidates = [0]
    else:
        qa = c*step**2//height
        qb, rem_b = divmod(step*(b+2*c*j)+delta, height)
        qc, rem_c = divmod(a+b*j+c*j*j+u, height)
        assert not rem_b and not rem_c and (qa | qb) & 1
        candidates = quadratic(qa, qb, qc, high_mod.bit_length()-1, count)
    assert len(candidates) <= 2
    found = []
    for t in candidates:
        coord = abs(start+stride*(j+t*step))
        offset = shared*(u+t*delta)
        n = fixed_term+unknown*coord**2
        if (p*(n-base)+offset) % period:
            continue
        stats["high accepted"] += 1
        slot = sum((offset % r != 0) << i for i, r in enumerate(primes))
        if offset == lows[slot] and n < 1 << (2*k):
            found.append((slot, coord, gcd(fixed, coord) == 1))
    return sorted(found)


def expand(line):
    if line is None:
        return []
    start, value, step, delta, count = line
    return [(start+i*step, value+i*delta) for i in range(count)]


def controls():
    stats = Counter()
    for a, b, c in product(range(-4, 5), range(-4, 5), range(-8, 9)):
        if not (a | b) & 1:
            continue
        for bits in (5, 7, 9, 11):
            n = 1 << (bits//2)
            oracle = [j for j in range(n) if (a*j*j+b*j+c) % (1 << bits) == 0]
            assert quadratic(a, b, c, bits, n) == oracle
            stats["quadratics"] += 1
            stats["two roots"] += len(oracle) == 2
    rng = Random(9101)
    for size in (8, 32, 128):
        height, cap = 1 << 48, 1003
        for _ in range(160):
            step = rng.choice((1, 2, 3, 5, 8, 11, 17))
            b = (height*rng.randrange(step))//step+rng.randrange(-64, 65)
            a = -b*rng.randrange(size)-rng.randrange(-cap, 2*cap)
            actual = low_line(a, b, height, cap, size, stats)
            oracle = [(j, (-a-b*j) % height) for j in range(size) if (-a-b*j) % height <= cap]
            assert expand(actual) == oracle
            stats["lines"] += 1
            stats["empty"] += not oracle
            stats["exact hits"] += len(oracle)
    print("controls", dict(stats))


def panels(d, gap, wheel):
    k = d+gap
    x = 1 << (2*k)
    period = 8*x
    shared = 1 << (d+1)
    step = wheel*shared
    primes = (67, 71)
    _, lows, shifts = addresses(step, period, 64, primes, (1, 1))
    rng = Random(d*100+gap)
    stats = Counter()
    for unknown in (3, 4):
        for i in range(48):
            if unknown == 3:
                v = rng.randrange(1, 1 << (k-2), 2)
                if v % 3 == 0:
                    v += 2
                value = ((1 << d)-1-4*v*v)*pow(3, -1, shared) % shared
                roots = simple_roots(1, 0, -value, d+1)
                y = roots[0]+(1 << d)*rng.randrange(1, 1 << (gap-2))
            else:
                y = 3+(1 << d)*rng.randrange(1, 1 << (gap-2))
                value = ((1 << d)-1-3*y*y)//4
                v = min(simple_roots(1, 0, -value, d-1))+(1 << (k-2))
                if v % 3 == 0:
                    v += 1 << (d-2)
            n = 4*v*v+3*y*y
            base = n-step*shifts[i % 4]
            if base <= 0 or base+step*shifts[-1] >= x:
                continue
            assert base % shared == (1 << d)-1 and base % 24 == 7
            for fixed in (v, v+6, 1):
                for other in (3, 4):
                    coordinate = fixed if other == 3 else (y if fixed == v else fixed)
                    actual = partners(base, k, d, primes, lows, coordinate, other, stats)
                    oracle = []
                    for slot, shift in enumerate(shifts):
                        residual = base+step*shift-(7-other)*coordinate**2
                        if residual <= 0:
                            continue
                        root = isqrt(residual//other)
                        if other*root*root == residual:
                            oracle.append((slot, root, gcd(coordinate, root) == 1))
                    assert oracle == actual
                    stats["probes"] += 1
                    stats["hits"] += len(oracle)
                    stats["gcd rejections"] += sum(not point[2] for point in oracle)
    assert stats["hits"] and stats["rows"]
    if wheel == 105:
        assert stats["long low lines"]
    print("dyadic d, gap, wheel", d, gap, wheel, dict(stats))


if __name__ == "__main__":
    controls()
    for wheel in (3, 105):
        panels(45, 4, wheel)
        panels(51, 6, wheel)
