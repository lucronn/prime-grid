"""Projective rigidity controls, two dense examples, and target direction counts."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import gcd, isqrt

from character import jacobi
from cubic_short import X
from dyadic import N_BITS, prove
from dyadic_check import replay
from probe import HI
from root_adaptive import check_pair, compressed, length_squared, reduce_pairs, weight_at
from root_mixed import DigitSolver
from root_mixed_bits import square
from root_mixed_price import M
from root_radix import terms
from structure import primes_through


def cross(a, b, n):
    # Ordinary long product, then reduce z^4=2^-n, clearing the denominator.
    out = [0]*4
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            wrap, slot = divmod(i+j, 4)
            out[slot] += x*y << (i*n//4+j*n//4+(1-wrap)*n)
    return out


def fractions():
    for n in (7, 31):
        p = 2**n-1
        assert prove(n, 1) and replay(n, 1)
        ratios = {}
        counts = Counter()
        rows = list(terms(n, 4, (-1, 0, 1)))
        for (x, a), (y, b) in product(rows, repeat=2):
            if x % p == 0 or y % p == 0:
                continue
            ratio = x*pow(y, -1, p) % p
            if ratio not in ratios:
                ratios[ratio] = (a, b)
                continue
            c, e = ratios[ratio]
            counts["equal ratios"] += 1
            counts["different lifts"] += cross(a, e, n) != cross(c, b, n)
        assert (counts["different lifts"] == 0) == (n == 31)
        print("cross-product census", n, len(ratios), dict(counts))


def examples():
    n, k, m = 31, 1, 4
    value = (k << n)-1
    assert prove(n, k) and replay(n, k)
    counts = Counter()
    for p, a, b, bottom, word in (
        (12941, 39, 303, (1, 1, -4, 2), (2248, -1222)),
        (2238749, 29, 17490, (3, 3, 8, -4), (-1014420, 808513)),
    ):
        assert all(p % r for r in primes_through(isqrt(p)))
        assert p % 4 == 1 and jacobi(value+1, p) == -1
        d = p*jacobi(p, value)
        assert 2*bottom[0]*bottom[3]+bottom[1]*bottom[2] == 0
        coeff = square(n, k, bottom)
        assert coeff[-1] == 0
        common = gcd(a, b)
        assert sum(x << (i*n//m) for i, x in enumerate(coeff)) == 2*d*common**2
        solver = DigitSolver(n, k, d, m, p//2, counts)
        poly, carries = compressed(n, k, m, 0, 1, a, b, d)
        assert poly == solver.exact_square(bottom)[:3] and tuple(carries.values()) == word
        for multiplier in range(1, common+1):
            x, y = multiplier*a//common, multiplier*b//common
            result = check_pair(solver, 0, x, y, True)
            limit = max(map(abs, bottom))
            found = []
            for denominator, digits in terms(n, m, range(-limit, limit+1)):
                counts["literal denominators"] += 1
                if ((x+128*y)**2-d*denominator**2) % value == 0 and gcd(denominator, value) == 1:
                    found.append(digits)
            assert bool(result) == bool(found) == (multiplier == common)
            if found:
                assert set(found) == {bottom, tuple(-v for v in bottom)}
        print("dense example", d, (a, b), bottom, "minimum multiplier in box", common)
    print("literal checks", counts["literal denominators"])


def directions():
    counts = Counter()
    for p in primes_through(127)[2:]:
        for w in range(1, p):
            u, v = reduce_pairs(w, p)
            short = min(b*b+min(b*w % p, -b*w % p)**2 for b in range(1, isqrt(2*p)+1))
            assert length_squared(u) == short
            assert 3*length_squared(u)*length_squared(v) <= 4*p*p
            limit = p-1
            left = isqrt(limit**2//(4*length_squared(u)))
            right = isqrt(limit**2//(4*length_squared(v)))
            points = set()
            for i in range(1, left+1):
                for j in range(1, right+1):
                    if gcd(i, j) > 1:
                        continue
                    a, b = i*u[0]+j*v[0], i*u[1]+j*v[1]
                    assert max(abs(a), abs(b)) <= limit and gcd(a, b) == 1
                    assert (a+w*b) % p == 0
                    points.add((abs(a), b if a > 0 else -b))
            assert len(points)*4 >= left*right
            counts["lattices"] += 1
            counts["directions"] += len(points)
    print("Gauss and primitive controls", dict(counts))


def bounds():
    atom = 1024*Q(314, 100)*HI/X
    # Primitive directions for one prescribed nonwrapping binomial slot pair.
    risk = atom*2**137*(316+68+1)
    assert risk < Q(1, 2**35)
    assert 2**316-1 > 4*(2**28)*M*2**256
    assert 2**316-1 > 4*(2**28)*M*2**(2*132)
    assert 2**316-1 < 4*(2**28)*M*2**(2*133)
    assert 2**128 > 2*2**125
    # Using 2p/sqrt(3) < 6p/5, and floor(x) >= x/2 on [1, infinity).
    directions_lower = Q(5*2**256, 6*16*4*X)
    assert directions_lower > 2**57
    print("short-vector bank risk, primitive floor, one bit each at 320 GB/s",
          float(risk), int(directions_lower), float(directions_lower/(8*320*10**9)))

    for h in (170, 7715):
        g = h//2
        squares = atom*2**144*(317*g*(g+1)//2+80*g)
        # Odd prime powers and the exceptional -4 times a fourth power.
        max_bits = 317*h+158+3
        other = atom*2**97*h*h*max_bits
        fourth = atom*2**74*h*max_bits
        assert 2*(h+M//2-h-1) < M
        print("maximum separation, square, higher, fourth, total", h, float(squares),
              float(other), float(fourth), float(squares+other+fourth))
    assert 9*244*2**8 < M and 10*244*2**9 >= M
    assert weight_at(N_BITS, 1, M, 0, 1) == 1 << 316


if __name__ == "__main__":
    fractions()
    examples()
    directions()
    bounds()
