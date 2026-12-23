"""Oriented odd-prime neighbors and their full ternary vector histograms."""

from collections import Counter
from functools import cache
from math import gcd, isqrt, prod

from quadratic_line_radius_strip_singular_grid_cmspintail import factors


def physical(v):
    a, b, c = v
    return a+2*b+c, a-3*c, a+c


def basis(z, x, w):
    assert (w-x) % 4 == (z-w) % 2 == 0
    c = (w-x)//4
    return w-c, (z-w)//2, c


def shell_points(value):
    """Enumerate lattice coordinates for 2 z² + x² + 5 w² = value."""
    bound = isqrt(value//5)
    for w in range(-bound, bound+1):
        limit = isqrt((value-5*w*w)//2)
        for z in range(-limit+(limit+w) % 2, limit+1, 2):
            square = value-5*w*w-2*z*z
            x = isqrt(square)
            if x*x == square:
                if (w-x) % 4 == 0:
                    yield basis(z, x, w)
                if x and (w+x) % 4 == 0:
                    yield basis(z, -x, w)


@cache
def shell(y):
    return tuple(v for v in shell_points(2*y*y) if normalized(v))


def normalized(v):
    z, x, _ = physical(v)
    return z % 4 == x % 4 == 1


def scale(n, v):
    return tuple(n*u for u in v)


def act(matrix, v):
    a, b, c = matrix
    i, j, k = v
    return tuple(i*s+j*t+k*u for s, t, u in zip(a, b, c))


def line(v, p):
    pivot = next((a for a in v if a % p), None)
    if pivot is None:
        return None
    inverse = pow(pivot, -1, p)
    return tuple(a*inverse % p for a in v)


def pair(a, b):
    z, x, w = physical(a)
    t, s, r = physical(b)
    return 2*z*t+x*s+5*w*r


def complete(a, b, p):
    z, x, w = physical(a)
    t, s, r = physical(b)
    normal = (5*(x*r-w*s), 10*(w*t-z*r), 2*(z*s-x*t))
    for sign in (1, -1):
        nums = [2*p*(i+j)+sign*k for i, j, k in zip((z, x, w), (t, s, r), normal)]
        if any(n % (6*p) for n in nums):
            continue
        u, v, h = [n//(6*p) for n in nums]
        if (v-h) % 4 or (u-h) % 2:
            continue
        c = basis(u, v, h)
        if tuple(i % 2 for i in c) == (0, 0, 1):
            assert pair(c, c) == 16*p*p and pair(a, c) == pair(b, c) == 4*p*p
            yield c


@cache
def unsigned_neighbors(p):
    first = []
    second = []
    for v in shell_points(8*p*p):
        parity = tuple(a % 2 for a in v)
        if parity == (1, 0, 0) and v > (0, 0, 0):
            first.append(v)
        elif parity == (0, 1, 0):
            second.append(v)
    maps = {}
    for a in first:
        for b in second:
            if pair(a, b) != 4*p*p:
                continue
            for c in complete(a, b, p):
                matrix = a, b, c
                directions = {line(v, p) for v in matrix} - {None}
                if not directions:
                    continue
                assert len(directions) == 1
                key = directions.pop()
                assert pair(key, key) % p == 0 and key not in maps
                maps[key] = matrix
    assert len(maps) == p+1
    return tuple(maps.values())


@cache
def neighbors(p, kind):
    # The mod-2 representatives of the normalized shell for y/2 odd and even.
    representative = basis(1, 1, 1) if kind else basis(1, 5, 1)
    result = []
    for matrix in unsigned_neighbors(p):
        if not normalized(act(matrix, representative)):
            matrix = tuple(scale(-1, v) for v in matrix)
        assert normalized(act(matrix, representative))
        result.append(matrix)
    return tuple(result)


def character(value, p):
    residue = pow(value, (p-1)//2, p)
    return -1 if residue == p-1 else residue


def signed(m):
    return m if m % 4 == 1 else -m


def parity_diff(a, b):
    return sum((a[key]-b[key]) % 2 for key in a.keys() | b.keys())


def transfer(y, p, stats):
    kind = (y//2) % 2
    start = shell(y)
    finish = Counter(shell(p*y))
    joined = Counter(act(matrix, v) for matrix in neighbors(p, kind) for v in start)
    stats["raw wrong"] += parity_diff(joined, finish)
    unaligned = Counter(act(matrix, v) for matrix in unsigned_neighbors(p) for v in start)
    stats["unnormalized"] += parity_diff(unaligned, joined)
    assert all(normalized(v) for v in joined)
    common = Counter(scale(signed(p), v) for v in start)
    chi = character(-5, p)
    if y % p == 0:
        old = joined.copy()
        old.subtract({v: chi*c for v, c in common.items()})
        stats["wrong repeated"] += parity_diff(old, finish)
        joined.subtract({scale(p*p, v): p for v in shell(y//p)})
        stats["repeated shells"] += 1
    else:
        joined.subtract({v: chi*c for v, c in common.items()})
    assert joined == finish
    stats["maps"] += (p+1)*len(start)
    stats["outputs"] += len(finish)
    stats["transfers"] += 1
    counts = Counter(physical(v)[1] for v in finish)
    for cutoff in (1, 7, 17):
        mask = prod(q for q in (3, 5, 7, 11, 13, 17) if q <= cutoff)
        got = Counter()
        expected = Counter()
        for x, value in counts.items():
            n = 2*(p*y)**2-x*x
            if n % 5 in (2, 3) and gcd(n, mask) == 1:
                for bits in (2, 3, 5, 8):
                    got[bits, x % (1 << bits)] += value
        radius = isqrt(2*(p*y)**2)
        for x in range(-radius+(radius+1) % 4, radius+1, 4):
            n = 2*(p*y)**2-x*x
            if n % 5 not in (2, 3) or gcd(n, mask) != 1:
                continue
            tau = prod(e+1 for _, e in factors(n))
            for bits in (2, 3, 5, 8):
                expected[bits, x % (1 << bits)] += tau//2
            stats["label checks"] += 1
        assert not parity_diff(got, expected)
        stats["occupied bins"] += len(got.keys() | expected.keys())


if __name__ == "__main__":
    for primes in ((3, 7, 11, 13), (17, 19, 23, 31)):
        stats = Counter()
        for p in primes:
            centers = {2*k for k in (1, 3, 5, 7, 9, p)} | {4*k for k in (1, 3, 5, 7, 9)}
            for y in sorted(centers):
                transfer(y, p, stats)
        print(primes, dict(stats))
