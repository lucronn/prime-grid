"""Uniform small-factor Jacobi independence and prime-rank controls."""

from collections import Counter
from itertools import combinations, product
from math import gcd, isqrt

from flint import fmpz, fmpz_poly

from character import jacobi
from prime_norm_window_wheel_binomialsign import insert
from prime_norm_window_wheel_quarterroot import evaluate


def sufficient(s, d, h):
    # Compare with powers of two by bit length, without constructing the field.
    norm2 = (d+1)*h*h
    paired_norm = isqrt((d+1)*norm2**2)
    pairs = (paired_norm-1)//2
    if (4*(2*d+1)).bit_length()+2*pairs > s:
        return False
    count = d*(2*h+1)**(d+1)
    collision = d*(norm2**d+1)
    spacing = 16*(2*d)**(d+1)*norm2**(2*d-1)
    return count.bit_length() <= s-1 and collision.bit_length() <= s+1 and spacing.bit_length() <= s


def caps():
    for s in (40, 1024, 83_047_170, 166_096_403):
        result = []
        for d in (1, 2, 3, 6, 64, 1024):
            lo, hi = 0, isqrt(s)+2
            while hi-lo > 1:
                mid = (lo+hi)//2
                if sufficient(s, d, mid):
                    lo = mid
                else:
                    hi = mid
            assert not sufficient(s, d, hi)
            result.append(lo)
        print("s, height cutoffs", s, result)
    assert sufficient(40, 3, 2)


def small_irreducible(p):
    d = len(p)-1
    if d == 1:
        return True
    for a in range(-abs(p[0]), abs(p[0])+1):
        for b in range(1, p[-1]+1):
            if not a or p[0] % a or p[-1] % b:
                continue
            if not sum(c*a**j*b**(d-j) for j, c in enumerate(p)):
                return False
    return True


def polynomials():
    pool = {}
    stats = Counter()
    for d in range(1, 4):
        for rest in product(range(-2, 3), repeat=d):
            for top in (1, 2):
                p = rest+(top,)
                if not p[0] or gcd(*p) > 1:
                    continue
                poly = fmpz_poly(list(p))
                unit, factors = poly.factor()
                irreducible = small_irreducible(p)
                assert unit == 1 and irreducible == (len(factors) == 1 and factors[0][1] == 1)
                stats["factor checks"] += 1
                if irreducible:
                    pool[p] = poly
                    stats[d] += 1
    peak = 0
    for a, b in combinations(pool.values(), 2):
        value = abs(int(a.resultant(b)))
        assert 0 < value <= 4**6 and 3*(value+1) < 1 << 41
        peak = max(value, peak)
        stats["pairs"] += 1
    print("small factors", dict(stats), "peak resultant", peak)
    return list(pool)


def rank(pool):
    s = 40
    basis = {}
    stats = Counter()
    for odd in range(1, 1 << 17, 2):
        p = (odd << (s+2))+1
        if p % 24 != 17 or pow(3, (p-1)//2, p) != p-1:
            continue
        assert odd < 1 << (s+2) and fmpz(p).is_prime()
        y = pow(3, 2*odd, p)
        assert pow(y, 1 << s, p) == p-1
        bits = 0
        for j, poly in enumerate(pool):
            x = evaluate(poly, y) % p
            sign = jacobi(x, p)
            assert sign == fmpz(x).jacobi(p)
            stats["signs"] += 1
            if not sign:
                stats["zero rows"] += 1
                break
            if sign < 0:
                bits |= 1 << j
        else:
            stats["rows"] += 1
            insert(basis, bits)
            if len(basis) == len(pool) and not stats["first full rank"]:
                stats["first full rank"] = stats["rows"]
            if stats["rows"] == len(pool)+32:
                break
    print("selected roots", dict(stats), "rank, last p", len(basis), p)
    assert stats["rows"] == len(pool)+32 and len(basis) == len(pool)


def examples(pool):
    relation = [(1, 0, 1), (-1, 1), (1, 1), (1, 1, 1), (1, -1, 1)]
    assert all(p in pool for p in relation)
    count = 0
    for p in range(17, 30000, 24):
        if (p-1) % 32 or not fmpz(p).is_prime():
            continue
        y = pow(3, (p-1)//16, p)
        assert pow(y, 8, p) == p-1
        signs = [jacobi(evaluate(poly, y), p) for poly in relation]
        assert 0 not in signs and signs.count(-1) % 2 == 0
        assert signs[0]*signs[0] == 1
        count += 1
    print("small-level dependence, duplicate controls", count)


def signatures():
    counts = []
    for s in range(2, 11):
        a = 1 << s
        basis = {}
        # 1+2cos(pi j/A) is negative iff 2A < 3j < 4A modulo the period.
        for odd in range(1, a, 2):
            bits = 0
            for i in range(1, a, 2):
                j = odd*i % (2*a)
                if 2*a < 3*j < 4*a:
                    bits |= 1 << (i//2)
            assert bits.bit_count() % 2
            insert(basis, bits)
        assert len(basis) == a//2
        counts.append(len(basis))
    print("unit signature ranks", counts)


if __name__ == "__main__":
    caps()
    polys = polynomials()
    rank(polys)
    examples(polys)
    signatures()
