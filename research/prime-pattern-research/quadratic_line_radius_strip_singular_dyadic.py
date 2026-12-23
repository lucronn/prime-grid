"""Exact miniature Gaussian dissections of one binary section."""

from collections import Counter
from fractions import Fraction as F
from math import gcd, isqrt

from structure import primes_through, strong_prime_check


def signed(n):
    return n if n % 4 == 1 else -n


def root(value, k):
    x = 1
    for j in range(3, k):
        if (x*x-value) % (2**(j+1)):
            x += 2**(j-1)
    assert (x*x-value) % 2**k == 0 and x % 4 == 1
    return x


def cosets(B, r):
    side = 2**r
    scale = 4*side*side
    for w in range(1, side, 4):
        x = root(-B-4*w*w, 2*r+2)
        shear = -2*w*pow(x, -1, side) % side
        c = (x*x+4*w*w+B)//scale
        d = (x*shear+2*w)//side
        yield w, x, shear, c, d


def positive(B, limit):
    counts = Counter()
    for t in range(1, isqrt(limit//B)+1, 2):
        for z in range(1, isqrt((limit-B*t*t)//4)+1, 2):
            base = B*t*t+4*z*z
            for x in range(1, isqrt(limit-base)+1, 2):
                A = base+x*x
                if A % 64 == 0:
                    counts[A, t, signed(z)] += 1
    return counts


def lattice(B, limit, r):
    side = 2**r
    scale = 4*side*side
    points = Counter()
    for w, x, shear, c, d in cosets(B, r):
        for shift in range(1, isqrt(limit//B)+1, 2):
            t = signed(shift)
            zmax = isqrt((limit-B*t*t)//4)
            first = -((zmax+w*t)//side)
            for v in range(first, (zmax-w*t)//side+1):
                z = w*t+side*v
                xmax = isqrt(limit-B*t*t-4*z*z)
                xbase = x*t+2*side*shear*v
                lo = -((xmax+xbase)//(scale//2))
                hi = (xmax-xbase)//(scale//2)
                for u in range(lo, hi+1):
                    a = c*t*t+(x*u+d*v)*t+(side*u+shear*v)**2+v*v
                    A = scale*a
                    assert A == (xbase+u*(scale//2))**2+4*z*z+B*t*t
                    points[A, shift, z] += 1
    return points


def checks(s):
    B, limit = 3**s, 32768
    source = positive(B, limit)
    labels, weighted, triples = 0, 0, 0
    for r in range(2, 7):
        scale = 2**(2*r+2)
        points = lattice(B, limit, r)
        assert points == {key: v for key, v in source.items() if key[0] % scale == 0}
        triples += sum(points.values())
        counts = Counter()
        for (A, t, _), value in points.items():
            counts[A, t] += value
        for A in range(scale, limit+1, scale):
            norm_bits = divisor_bits = 0
            for t in range(1, isqrt((A-1)//B)+1, 2):
                n = A-B*t*t
                pairs = sum(n % j == 0 for j in range(1, isqrt(n)+1))
                assert pairs % 2 == counts[A, t] % 2
                labels += 1
                mask = 1+2*(t % 3 == 0)+4*(((t*t-1)//8) % 8)
                if counts[A, t] % 2:
                    norm_bits ^= mask
                if pairs % 2:
                    divisor_bits ^= mask
            assert norm_bits == divisor_bits
            weighted += 5
    print("Exponent, triples, labels, weighted bits", s, triples, labels, weighted)


def rectangles():
    secants = 0
    for r in range(3, 11):
        B = 3**9
        scale = 2**(2*r+2)
        representatives = list(cosets(B, r))
        for i, (w, x, _, _, _) in enumerate(representatives):
            for y, u, _, _, _ in representatives[:i]:
                assert ((2*x-u)**2+4*(2*w-y)**2+B) % scale
                secants += 1
    print("Escaping secants", secants)
    for r in range(6, 13):
        side = 2**r
        limit = side//32
        shears = Counter(L for _, _, L, _, _ in cosets(3**9, r))
        assert shears == {L: 2 for L in range(6, side, 8)}
        good = set()
        radius = isqrt(limit)
        for a in range(-radius, radius+1):
            for b in range(1, radius+1):
                if a*a+b*b > limit or gcd(a, b) != 1:
                    continue
                for L in shears:
                    g = gcd(a-L*b, side)
                    h = gcd(b+L*a, side)
                    assert min(g, h) == 1
                    index = side*(a*a+b*b)//(g*h)
                    if index <= limit:
                        good.add(L)
        assert len(good) <= limit*sum(F(1, j) for j in range(1, radius+1))
        print("Half-depth, distinct shears, cutoff, cheap", r, len(shears), limit, len(good))


def direction(p, t, side):
    u, v = p, pow(2, (p-1)//4, p)
    assert p % 8 == 5 and v*v % p == p-1
    while v*v > p:
        u, v = v, u % v
    x, y = v, isqrt(p-v*v)
    assert x*x+y*y == p
    if y % 2:
        x, y = y, x
    assert x % 2 == 1 and y % 4 == 2
    return signed(y//2)*pow(signed(t), -1, side) % side


def isolate(s, k):
    B, side = 3**s, 2**(k//2-1)
    step = 147*2**k
    start = 27*B//2+1
    trial = primes_through(isqrt(18*B))
    for t in (1, 3):
        other = 4-t
        r = next(2**k*i for i in range(147)
                 if (2**k*i-B*other**2) % 49 == 7 and (2**k*i) % 3 == 1)
        found = {}
        tries = 0
        for A in range(start+(r-start) % step, 18*B, step):
            tries += 1
            p = A-B*t*t
            assert A-B*25 < 0 and (A-B*other**2) % 49 == 7
            if strong_prime_check(p):
                w = direction(p, t, side)
                if w not in found:
                    assert all(p % q for q in trial if q*q <= p)
                    found[w] = A
            if len(found) == side//4:
                break
        assert set(found) == set(range(1, side, 4))
        print("Isolating exponent, k, t, slopes, tries", s, k, t, len(found), tries)


def target():
    r, n = 23, 2**18
    limit = 2**16
    harmonic = sum(F(1, j) for j in range(1, 257))
    assert harmonic < 7
    strict = 2*(2**(r-3)-7*limit)*limit
    assert strict > 2**36
    print("Rectangular strict floor, microseconds per product", strict,
          238_684*10**6/strict, 15_277*10**6/strict)
    assert 2**48//(4*34)-2**24*34 > 2**19+n
    odd_bits = 110_730_944+774_905+96*(n-1)
    precision = 14_700_000
    degree_bits = odd_bits+2*(precision+1)
    assert degree_bits < 166_072_000
    assert (odd_bits+precision+1)*2*7//10+3 < 2**28
    assert 332_192_831*7//10+1 < 2**28
    main = 332_192_809-166_072_000-28
    assert main > 166_096_416+31+2
    print("Odd bits, degree bits, main exponent, rank exponent",
          odd_bits, degree_bits, main, 2*precision-31)


if __name__ == "__main__":
    target()
    rectangles()
    for exponent in (1, 3, 5, 7, 9):
        checks(exponent)
    for args in ((15, 8), (17, 10), (19, 12)):
        isolate(*args)
