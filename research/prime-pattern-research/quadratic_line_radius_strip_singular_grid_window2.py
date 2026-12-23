"""Check the reduced real cone and the lifted collision in two norm forms."""

from collections import Counter
from fractions import Fraction
from functools import cache
from math import isqrt


def signed(value):
    return value if value % 4 == 1 else -value


@cache
def points(n, sigma):
    upper = isqrt((n-1)//(6 if sigma == 6 else 2))
    result = []
    for y in range(1, upper+1, 2):
        square = n-sigma*y*y
        x = isqrt(square)
        if x*x == square:
            assert sigma == 6 or x > 2*y
            result.append((x, y))
    return result


def marks():
    stats = Counter()
    for n in range(7, 12288, 24):
        divisors = sum(n % d == 0 for d in range(1, isqrt(n)+1))
        stats['labels'] += 1
        stats['prime' if divisors == 1 else 'composite'] += 1
        if divisors > 1 and divisors % 2:
            stats['extra'] += 1
        for sigma in (6, -2):
            assert len(points(n, sigma)) % 2 == divisors % 2
        oversized = sum(isqrt(n+2*y*y)**2 == n+2*y*y
                        for y in range(1, isqrt(n)+1, 2))
        stats['wrong cone'] += oversized % 2 != divisors % 2
    assert stats['wrong cone'] and stats['extra']
    print("Divisors and norm forms", dict(stats))


@cache
def root(square, modulus):
    residues = [u for u in range(1, modulus//2, 4) if (u*u-square) % modulus == 0]
    assert len(residues) == 1
    return residues[0]


def base(a, d, c, companion, sigma):
    left = root((a-c) % d, d)
    right = root((a-companion) % d, d)
    target = ((c+companion-a)//2*pow(sigma//2, -1, d//2)) % (d//2)
    last = root(target, d//2)
    return left, right, last


def lift(roots, d, sigma, h, k):
    left, right, last = roots
    assert left == right
    return left**2+right**2+sigma*last**2+d*(left*h+sigma//2*last*k)


def recover(a, d, sigma):
    if sigma == -2:
        assert (a//2+1) % 8 == 5
        return set()
    roots = base(a, d, -1, -1, sigma)
    s, _, t = roots
    limit = 4*isqrt(a)//d+3
    result = set()
    for k in range(-limit, limit+1):
        y = t+d//4*k
        first = (a-lift(roots, d, sigma, 0, k))//d*pow(s, -1, d//8)
        for h in range((first+limit) % (d//8)-limit, limit+1, d//8):
            total = 2*s+d//2*h
            delta = 2*(a-sigma*y*y)-total*total
            if delta < 0 or isqrt(delta)**2 != delta:
                continue
            diff = isqrt(delta)
            w, x = (total-diff)//2, (total+diff)//2
            if (w-s) % (d//2) or (x-s) % (d//2):
                continue
            assert w*w+x*x+sigma*y*y == a
            result.add((min(abs(w), abs(x)), max(abs(w), abs(x)), abs(y)))
    return result


def roots_at_31(square, height):
    roots = [y for y in range(1, 31) if (y*y-square) % 31 == 0]
    modulus = 31
    for _ in range(1, 2*height):
        roots = [y+j*modulus for y in roots for j in range(31)
                 if ((y+j*modulus)**2-square) % (31*modulus) == 0]
        modulus *= 31
    return roots


def cases(a, d, stats, height=0):
    stats['rows'] += 1
    for sigma in (6, -2):
        direct = set()
        for w in range(1, isqrt(a)+1, 2):
            n = a-w*w
            if w % 3 == 0 or (n+1) % d:
                continue
            for x, y in points(n, sigma):
                stats['definite' if sigma == 6 else 'real'] += 1
                # Each sign is fixed separately before taking the low words.
                u, v, z = map(signed, (w, x, y))
                companion = (a-x*x) % d
                s, r, t = base(a % d, d, -1, companion, sigma)
                i, rem_i = divmod(u-s, d//2)
                j, rem_j = divmod(v-r, d//2)
                k, rem_k = divmod(z-t, d//4)
                assert rem_i == rem_j == rem_k == 0
                predicted = s*s+r*r+sigma*t*t+d*(s*i+r*j+sigma//2*t*k)
                assert (predicted-a) % (d*d//8) == 0
                stats['stronger lift failures'] += (predicted-a) % (d*d//4) != 0
                stats['merge failures'] += (predicted+d*(s-r)*j-a) % (d*d//8) != 0
                if height and w % 31:
                    modulus = 31**(2*height)
                    assert y % 31 and 2*(4*isqrt(a)//d+3) < modulus
                    square = -(w*w+x*x)*pow(sigma, -1, modulus) % modulus
                    check = roots_at_31(square, height)
                    assert len(check) == 2 and z % modulus in check
                    stats['unit root pairs'] += 1
                elif height and y % 31 == 0:
                    stats['nonprimitive exceptions'] += 1
                if companion == d-1:
                    direct.add((min(w, x), max(w, x), y))
        assert direct == recover(a, d, sigma)
        stats['swaps'] += sum(w != x for w, x, _ in direct)
        stats['diagonals'] += sum(w == x for w, x, _ in direct)


def centers():
    total = Counter()
    for start, stop, depths in [(8, 6144, (5, 6)), (6152, 12288, (7, 8))]:
        stats = Counter()
        for a in range(start, stop, 48):
            for depth in depths:
                cases(a, 2**depth, stats)
        print("Center range", start, stop, dict(stats))
        total.update(stats)
    stats = Counter()
    for b, height in [(1, 1), (7, 1), (25, 1), (1, 2)]:
        for depth in (range(5, 9) if b == 25 else (7, 8)):
            cases(8*b*31**(2*height), 2**depth, stats, height)
    print("Powered control", dict(stats))
    total.update(stats)
    assert total['stronger lift failures'] and total['swaps'] and total['diagonals']
    assert total['merge failures'] and stats['unit root pairs'] and stats['nonprimitive exceptions']


def bounds():
    a, depth, wheel = 117510945, 24, 155608
    # Highest possible prime product, height and lift count in bits.
    count = (2*a-3)//2048
    assert count == 114756 and count < 2**17
    base_bits = 3+3*2**(depth-3)+210*(wheel+1)+2048*count
    assert base_bits+58000000 < 332192808
    high = 332192808+10*2**(depth-6)
    assert high < 3*a-3 and 8*(2**26-2**(depth-6)) > 332192808
    radius = 49900000
    assert high < 2*(radius+a-4)
    # Main term x / (2 g log x), less two endpoint errors and old draws.
    eligible = Fraction(2**2048, 6*2**43*1420)-2**1037-count
    assert eligible > 2**1989 and 2**2004/eligible < 4261
    entropy = (1989-17)*count
    # Two independent high indices, two forms and at most two roots at 31.
    shifts = 2*(radius+1)
    gap = entropy-a-shifts-wheel-26-8000000-2
    assert gap > 800000
    assert radius+1 < 58000000
    assert pow(31, 2**(depth-5), 2**depth) == 1
    assert pow(31, 2**(depth-6), 2**depth) != 1
    r = next(u for u in range(1, 32, 2) if (u*u-u+8) % 32 == 0)
    z = next(u for u in range(1, 32, 2) if pow(u, 3, 32) == r)
    assert (7*(z-2*pow(z, -1, 32)))**2 % 64 == 1
    print("Height, entropy, gap", high, entropy, gap)
    print("Extra trials, random bytes and signs", count*4261,
          (count*4261*2004+7)//8, count*wheel)
    p, z = high-a-1, a-2
    for linear in (0, .001):
        proof = (2*(2*p+z)*.0066899224+(8*p+3*z)*linear)/86400
        print("Proof and replay, remaining days", proof, 290-.00636-proof)


if __name__ == "__main__":
    marks()
    centers()
    bounds()
