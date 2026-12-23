"""Finite wheel screen and reduced frame controls on the dyadic family."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import ceil, exp, gcd, isqrt, log, log1p, prod
from time import process_time

import numpy as np

from cycle_bit import SQUARE_SECONDS
from quadratic_fraction import center, four_squares, mul, rotate
from quadratic_gaussian import bilinear
from quadratic_neighbors import star, two_squares
from quadratic_reverse import norm
from quadratic_single_bounds import B, LIVE, M, N, prime_segments


def modular_powers(base, exponent, primes):
    values = base.copy()
    for bit in bin(exponent)[3:]:
        values = values*values % primes
        if bit == "1":
            values = values*base % primes
    return values


def wheel():
    j_max = 12
    low, high = 3 << (j_max-2), 7 << (j_max-3)
    blocked = {}
    count = 0
    for primes in prime_segments(25):
        count += len(primes)
        values = modular_powers((primes+1)//2, N-j_max, primes)
        for i in np.flatnonzero(values <= high):
            p, value = int(primes[i]), int(values[i])
            first = low+(value-low) % p
            for numerator in range(first, high+1, p):
                blocked.setdefault(numerator, p)
    assert count == 2_063_688
    assert 2*LIVE < B and (3*pow(2, N-2, 313)-1) % 313 == 0
    for numerator, p in blocked.items():
        assert (numerator*pow(2, N-j_max, p)-1) % p == 0
    passing = []
    for numerator in range(low, high+1):
        if numerator not in blocked:
            shift = (numerator & -numerator).bit_length()-1
            passing.append((j_max-shift, numerator >> shift))
    passing.sort()
    print("Odd primes, excluded, passing, first", count, len(blocked), len(passing), passing[:5])
    j, m = passing[0]
    ratio = Q(m, 2**j)
    z = ratio/(2*LIVE)
    assert N-j >= M
    assert (ratio-Q(1, 2**100))**2-(z+Q(3, 2**56))**2*(2*LIVE-1)**2 > Q(1, 2**27)
    assert z*(2*LIVE+1) > ratio
    return j, m


def sigma(n):
    root = isqrt(n)
    total = sum(i+n//i for i in range(1, root+1) if n % i == 0)
    return total-root if root*root == n else total


def directions(j, m):
    radius_sq = 2*m*(2 << j)
    sums = []
    while radius_sq % 4 == 0:
        total = sum(sigma(radius_sq-z*z) for z in range(1, isqrt(radius_sq-1)+1, 2))
        sums.append(total)
        radius_sq //= 4
    assert all(a == 8*b for a, b in zip(sums, sums[1:]))
    assert sums[0] == 35_389_440
    print("Divisor sums, signed directions, reduced directions",
          sums, 16*sums[0], sums[0]//8)
    return sums[0]//8


def price(count):
    rate = 30.8640344054*1.000013398/(2*N*log(2))
    reciprocal = 0.058664890+(N//25-6_283_258)/2**28
    assert exp(2*reciprocal/(1-2/B)) < 1.128
    path = (2*N-2)*SQUARE_SECONDS+Q(2*N-M-1, 1000)
    reserve = 75*86400+Q(LIVE, 1000)
    for multiplier in (1-2.044e-9, 1.128):
        trials = ceil(log(.5)/log1p(-rate*multiplier))
        print("Rate endpoint, mean, trials, T4-years", multiplier, rate*multiplier*LIVE,
              trials, float((reserve+(trials+1)*path)/(365*86400)))
    print("Allowed seconds per direction", float((365*86400-reserve-2*path)/count))


def add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def scale(x, k):
    return tuple(a*k for a in x)


def inner(p, q):
    return add(mul(p[0], star(q[0])), mul(p[1], star(q[1])))


def dot(v, z):
    return sum(a*b for a, b in zip(v, z))


def gram_passes(v, s, b):
    if b == 0:
        # At W=T the rounding distance is one. Only the positive tie can pass.
        return (1, 0, 0, 0, 0) if v[0] == -1 else None
    common = gcd(s, b)
    m, c = s//common, b//common
    ell = tuple(center(c*x+(m if i == 0 else 0), 2*m) for i, x in enumerate(v))
    if norm(ell) != m*(m-2*c) or dot(v, ell) != -m:
        return None
    z = tuple((y-c*x)//m for x, y in zip(v, ell))
    assert norm(z) == b*b+1 and dot(v, z) == -s*b-1
    assert z[0] % 2 and all(x % 2 == 0 for x in z[1:])
    odd = (m-2*c)//2
    vector = add(scale(v, 2*odd), ell)
    assert dot(ell, vector) == 0
    assert norm(vector) == 2*odd*m*(s*s-2*s*b-1)
    for i, (x, y) in enumerate(zip(vector, ell)):
        expected = 2*odd*pow(c, -1, 2*m)*(y-(m if i == 0 else 0))+y
        assert (x-expected) % (4*odd*m) == 0
    return z


def reconstruct(p, q, z, s, b):
    # D = -Q (H(Z)-bI), then lambda = D P*/2.
    left = add(scale(q[0], b-z[0]), mul(q[1], scale(star(z[1:]), -1)))
    right = add(mul(q[0], scale(z[1:], -1)), scale(q[1], b+z[0]))
    d = left, right
    assert inner(d, q) == (-2, 0, 0, 0)
    assert inner(d, d) == (2*s-4*b, 0, 0, 0)
    twice = inner(d, p)
    assert all(x % 2 == 0 for x in twice)
    point = tuple(x//2 for x in twice)
    assert norm(point) == s*s-2*s*b-1
    for x, y, w in zip(p, q, d):
        assert mul(point, x) == add(y, scale(w, s))
        assert all((i-j) % 2 == 0 for i, j in zip(y, w))
    return point


def replay(t):
    s = t//2
    rows = two_squares(s*s)
    units = list(four_squares(rows, 1))
    bins = sorted((s*s-a-1)//(2*s) for a in range(2*t-1, s*s, 2*t))
    actual = Counter()
    reduced = Counter()
    reference = Counter()
    counts = Counter()
    for b in bins:
        a = s*s-2*s*b-1
        for point in four_squares(rows, a):
            reference[a, bilinear(point)] += 1
    for u in range(1, s, 2):
        first = [x for x in four_squares(rows, u) if x == min(mul(e, x) for e in units)]
        last = list(four_squares(rows, t-u))
        pairs = {mul(star(x), y): (x, y) for x, y in product(first, last)}
        assert len(pairs) == len(first)*len(last)
        counts["vectors"] += len(pairs)
        for r, p in pairs.items():
            v = (u-s,)+r
            assert norm(v) == s*s
            for b in bins:
                z = gram_passes(v, s, b)
                if z is None:
                    continue
                q = pairs[scale(star(r), -1)][::-1]
                assert inner(p, q) == (0, 0, 0, 0)
                point = reconstruct(p, q, z, s, b)
                a = norm(point)
                counts["reconstructed"] += 1
                w = rotate(star(point), (0, 0, 1, 0))
                h, k = w[1]//2, w[3]//2
                labels = (h+k, -h-k, h-k, k-h)
                assert h+k == bilinear(point)
                actual.update((a, label) for label in labels)
                if prod(r) < 0:
                    continue
                orbit = {mul(mul(e, r), f) for e, f in product(units, repeat=2)}
                assert len(orbit) == 32 and all(prod(y) > 0 for y in orbit)
                if r == min(orbit):
                    reduced.update((a, label) for label in labels)
                    counts["reduced"] += 1
    assert counts["vectors"] == t**3//2
    assert actual == {key: 4*n for key, n in reference.items()}
    assert reference == {key: 16*n for key, n in reduced.items()}
    assert counts["reconstructed"] == sum(reference.values())
    assert counts["reconstructed"] == 8*sum(sigma(s*s-2*s*b-1) for b in bins)
    print("Frame controls", t, dict(counts), "trials", counts["vectors"]*len(bins),
          "signed bins", len(reference))


def local_action():
    checks = 0
    for p in (7, 11, 13, 17, 19, 23, 29, 31):
        for a in range(1, p):
            x, y = next((x, y) for x, y in product(range(1, p), repeat=2)
                        if (x*x+y*y) % p == a)
            first, second = (x, 0, y, 0), (x, y, 0, 0)
            unit = scale(mul(second, star(first)), pow(a, -1, p))
            assert norm(unit) % p == 1 and bilinear(first) % p == 0
            assert bilinear(mul(unit, first)) % p == x*y % p != 0
            checks += 1
    print("Local changes of determinant", checks)


if __name__ == "__main__":
    start = process_time()
    price(directions(*wheel()))
    print("Wheel CPU", process_time()-start)
    start = process_time()
    for size in (8, 16, 32, 64):
        replay(size)
    local_action()
    print("Frame CPU", process_time()-start)

