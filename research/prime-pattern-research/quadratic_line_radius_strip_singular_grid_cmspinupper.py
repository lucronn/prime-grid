"""Selberg denominators, conditioned norm weights and endpoint checks."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import comb, gcd, isqrt, prod

from quadratic_line_radius_strip_singular_grid_cmspinjoin import raw_labels, spin


ACTIVE = (7, 17, 23, 31, 41, 47, 71, 73, 79, 89, 97)


def characters(n):
    a = (0, 1, 0, -1, 0, -1, 0, 1)[n % 8]
    b = 0 if n % 2 == 0 or n % 5 == 0 else (1 if n % 20 < 10 else -1)
    return a, b, a*b


def word_rate(p):
    if characters(p)[2] == 1:
        return F(4*p-2, p*(p+1))
    return F(2, p*(p-1))


def shell():
    for p in ACTIVE[:5]:
        total = hits = axes = 0
        for x, u, v in product(range(p), repeat=3):
            if (x*x+12*u*u-8*u*v+3*v*v-8) % p:
                continue
            total += 1
            hits += (x*x-8) % p == 0
            axes += u == v == 0
        assert axes == 2 and F(hits, total) == word_rate(p)
        reduced = F(hits-axes, total-axes)
        assert reduced == (F(4, p+2) if characters(p)[2] == 1 else 0)
        assert reduced != word_rate(p) != F(2, p)
        print("Local shell", p, total, hits, reduced)


SMALL_PRIMES = [n for n in range(2, 12000) if all(
    n % p for p in range(2, isqrt(n)+1))]


@cache
def prime(n):
    assert n < 12000**2
    for p in SMALL_PRIMES:
        if p*p > n:
            break
        if n % p == 0:
            return False
    return n > 1


def collapses():
    checks = 0
    for p in range(7, 4097):
        if p % 8 not in (1, 7) or not prime(p):
            continue
        modulus, j = p, 1
        paths = roots = F(0)
        while modulus <= 4096:
            if characters(p)[2] == 1:
                paths += F(comb(j+3, 3), modulus)
            elif j % 2 == 0:
                paths += F(j//2+1, modulus)
            roots += F(j+1, modulus)
            assert paths <= word_rate(p)/(1-word_rate(p))
            assert roots <= F(2, p-2)
            modulus *= p
            j += 1
            checks += 2
    print("Prime power comparisons", checks)


def selberg(rate):
    primes = ACTIVE[:5]
    odds = {p: rate(p)/(1-rate(p)) for p in primes}
    subsets = [tuple(p for p, flag in zip(primes, flags) if flag)
               for flags in product((0, 1), repeat=len(primes))]
    weights = {prod(s): prod(odds[p] for p in s) for s in subsets if prod(s) <= 161}
    denom = sum(weights.values())
    coefficients = {}
    for s in subsets:
        d = prod(s)
        if d in weights:
            sub = sum(v for n, v in weights.items() if d*n <= 161 and gcd(d, n) == 1)
            value = (-1)**len(s)*prod(1+odds[p] for p in s)*sub/denom
            assert abs(value) <= 1
            coefficients[d] = value
    mean = F(0)
    for s in subsets:
        mass = prod(rate(p) if p in s else 1-rate(p) for p in primes)
        square = sum(v for d, v in coefficients.items() if prod(s) % d == 0)**2
        assert square >= int(not s)
        mean += mass*square
    assert mean == 1/denom
    print("Selberg subsets", len(subsets), "denominator", denom)


def signed_counts(heights):
    stats = Counter()
    for k in heights:
        words = Counter(spin(signs, False)[1] for signs in product((1, -1), repeat=k))
        assert sum(words.values()) == 1 << k
        selected = Counter()
        found = Counter()
        for z, n in raw_labels(2*k+1):
            if not prime(n):
                continue
            stats["all primes"] += 1
            if z % 5 in (0, 1, 4):
                assert words[z] == 1
                selected[z] += 1
                stats["selected"] += 1
            else:
                assert not words[z]
                stats["omitted five"] += 1
        for z, count in words.items():
            n = (8 << (2*k))-z*z
            if prime(n):
                found[z] += count
        for m in range(2, 6):
            mod = 4 << m
            left = Counter(z % mod for z in selected.elements())
            right = Counter(z % mod for z in found.elements())
            assert all(left[y] == right[y] for y in range(1, mod, 4))
            stats["signed residues"] += 1 << m
    print("Heights", heights, dict(stats))


def production():
    cutoff = 65520
    scale = 1 << 48
    sums = [0, 0, 0]
    for n in range(1, cutoff+1):
        for i, value in enumerate(characters(n)):
            sums[i] += (scale*value)//n
    lower = [F(total, scale)-F(bound, cutoff) for total, bound in zip(sums, (1, 4, 8))]
    assert min(lower) > F(6232, 10000) and max(lower) < F(3, 2)
    assert prod(lower) > F(8695, 10000)
    print("Floored character bounds", [int(x*10**7) for x in lower])
    odd = F(31416, 10000)**2/8 * prod(1-F(1, p*p) for p in ACTIVE)
    assert 2*odd**2*F(24, 25) < F(2759, 1000)
    assert 2*odd < F(2398, 1000)
    k = 166490646
    m = k//16
    r = k-128
    bits = 22545000
    assert r-3*m-6*bits >= 2*(1700+48+3)
    assert 1 + bits*F(7, 10) < 1 << 24
    log2_lower = F(6931, 10000)
    assert F(5, 10000)*bits*log2_lower > 105
    word = F(2759, 869)/(bits*log2_lower) + F(1, 1 << 1700)
    assert word < F(204, 10**9)
    assert word*F(10001, 8480) < F(241, 10**9)
    print("Word ceiling before rounding", float(word))
    for size, level, ceiling in ((k-m, 78042300, 712), (2753461, 1376600, 40400),
                                 (1180597, 590160, 94200)):
        assert 1 + level*F(7, 10) < 1 << 26
        assert size-2*level-52-2 >= 200
        assert F(2, 10000)*level*log2_lower > 3
        upper = F(2398, 623)/(level*log2_lower) + F(1, 1 << 200)
        assert upper < F(ceiling, 10**10)
        print("Progression size and level exponents", size, level, "upper", float(upper))


if __name__ == "__main__":
    production()
    shell()
    collapses()
    selberg(word_rate)
    selberg(lambda p: F(2, p))
    signed_counts((4, 6, 8))
    signed_counts((10, 12))
