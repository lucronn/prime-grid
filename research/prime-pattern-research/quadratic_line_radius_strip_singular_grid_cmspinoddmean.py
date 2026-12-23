"""Exact small checks for the mean number of signed shell hits."""

from collections import Counter
from fractions import Fraction as F
from itertools import accumulate
from math import comb, gcd, isqrt, prod


HEIGHT = 332981295
U, M, R, B = 108648096, 54999925, 110745323, 1 << 20
DIVISOR_BITS, SIEVE_BITS = 140000000, 5000000


def chi8(n):
    if n % 2 == 0:
        return 0
    return 1 if n % 8 in (1, 7) else -1


def chi20(n):
    if gcd(n, 10) > 1:
        return 0
    return (1 if n % 4 == 1 else -1) * (1 if n % 5 in (1, 4) else -1)


def chi40(n):
    return chi8(n) * chi20(n)


def squarefree_bound():
    assert F(21, 50) * HEIGHT < DIVISOR_BITS
    mass = [comb(40, r) * F(9, 8) ** r for r in range(19)]
    assert sum(mass) > 2 * 2**40
    assert sum(r * m for r, m in enumerate(mass)) <= F(21, 50) * 40 * sum(mass)
    bounds = []
    for k in range(1, 80):
        numerator = sum(comb(k, r) * 9**r * 8**(k-r) * (21*k - 50*r)
                        for r in range(21*k//50 + 1))
        bounds.append((F(21*k * 16**k, numerator), k))
    worst, k = max(bounds)
    assert worst < 14
    print("Squarefree base maximum, k, block multiple", float(worst), k, float(sum(mass)/2**40))

    single = 1 + F(9, 8)
    double = single + 57
    assert double**2 >= 5**5
    assert max(F(5, single), F(9, 1 + 2*F(9, 8)), F(25, double),
               F(125, double), F(375, double*single), F(625, double**2)) < 3


def lattice_error():
    bits = DIVISOR_BITS + 2*SIEVE_BITS
    area = M + U
    assert 1 + bits * F(694, 1000) < 2**27
    assert M + 2 < 2**26
    tau_bits = F(2*R + 14, 20) + 2**19 + 1 + 4*1024
    assert tau_bits < 11604000
    mixed = 6 + F(bits + 16383*27 + 26 + 11604000 - area, 2)
    constant = 4 + bits + 127*27 - area
    assert 3 * 27 * F(694, 1000) < 60
    small = 256 * 2**15
    large = 2 * (128 + 128**2) * 60 / F(69, 100)
    axis = 3 + U + 2*B + small + large - area
    assert max(mixed, constant, axis) + 2 < -800000
    print("Error bits, mixed, constant, axis", mixed, constant, float(axis))


def euler_bounds():
    assert [n for n in range(40) if chi8(n) == chi40(n) == 1] == [1, 7, 9, 23]
    assert [n for n in range(40) if chi8(n) == 1 and chi40(n) == -1] == [17, 31, 33, 39]
    for f, lo, hi in ((chi8, 60, 65), (chi20, 135, 150), (chi40, 90, 110)):
        prefix = list(accumulate(f(n) for n in range(1, 41)))
        assert prefix[-1] == 0 and max(map(abs, prefix)) <= 4
        value = sum(F(f(n), n) for n in range(1, 401))
        error = F(4, 400) + F(42, 700000)
        assert F(lo, 100) < value-error and value+error < F(hi, 100)
        print(f.__name__, "partial sum", float(value))

    # Upper Rankin product, first 1000 only. For larger primes bound by all integers.
    assert 24 * F(1, 7) / (1 - F(5, 28)) < 5
    assert 48 * F(1, 7) / (1 - F(25, 112)) < 9
    assert 2**101 * F(49, 100)**100 < 1
    assert 2**7 < F(5, 3)**10
    primes = [p for p in range(7, 1001) if chi8(p) == chi40(p) == 1
              and all(p % j for j in range(2, isqrt(p)+1))]
    correction = prod(1 + F(119, p*p) for p in primes) / (1 - F(180, 1000))
    product = 200000001 * F(65, 100) * F(11, 10) * F(3, 2) * F(51, 100)
    assert product**9 < 34000**16
    upper = F(5, 3) * 34000 * correction

    # Tilted squarefree denominator for the excluded valuations.
    assert 1 - 6*(F(1, 17**2) + F(1, 2*17)) > F(4, 5)
    assert F(1, 2) * F(24, 25) > F(2, 3)**2
    assert F(34, 15) * (700000 + 2) < F(69, 100) * SIEVE_BITS / 2
    lower_squared = F(4, 15)**2 * 700000 * F(6, 10) / (F(11, 10)*F(3, 2))
    assert lower_squared > 134**2
    price = 21 * upper / 134
    assert price + 1 < 55000
    print("Primes, correction, divisor upper, per-slot upper",
          len(primes), float(correction), float(upper), float(price))
    n = 14235939
    assert n * 55000 < 2**40
    assert 8 * n * 55000 * 500 < 2**52
    print("Lag-21 root mean upper, eight-group cap at .002", n*55000, 8*n*55000*500)


def representations(limit):
    signed = Counter()
    for z in range(-isqrt(limit), isqrt(limit)+1):
        if z % 4 == 1:
            for w in range(-isqrt(limit), isqrt(limit)+1):
                if w % 4 == 1:
                    signed[2*z*z + 5*w*w] += 1
    return signed


def counts():
    signed = representations(16384)
    for lo, hi in ((1, 4096), (4097, 16384)):
        checked = no_inert = primitive = 0
        for n in range(lo, hi+1):
            if n % 8 != 7 or n % 5 not in (2, 3):
                continue
            m, split, distinct, bad = n, 1, 1, False
            for p in range(3, isqrt(n)+1, 2):
                if m % p:
                    continue
                e = 0
                while m % p == 0:
                    e += 1
                    m //= p
                if chi40(p) == 1:
                    split *= e+1
                    distinct *= 2
                else:
                    bad |= bool(e % 2)
                    distinct = 0
            if m > 1:
                if chi40(m) == 1:
                    split *= 2
                    distinct *= 2
                else:
                    bad = True
                    distinct = 0
            assert 2*signed[n] == (0 if bad else split)
            no_inert += 2*signed[n] != split
            primitive += 2*signed[n] != distinct
            checked += 1
        assert min(primitive, no_inert) > 0
        print("Shell interval, checked, omitted inert, primitive only", lo, hi, checked, no_inert, primitive)


def local_boxes():
    for p in (3, 5, 7, 17, 23, 31):
        split = chi8(p) == 1
        q = p*p
        for frozen in (True, False):
            ones = squares = 0
            for y in ([1] if frozen else range(q)):
                residue = (2*y*y) % q
                for x in range(q):
                    n = (residue - x*x) % q
                    if n % p == 0:
                        squares += n == 0
                        ones += n != 0
            total = q if frozen else q*q
            expected = 2 * F(p-1, p*p) if split else F(0)
            if not frozen:
                expected *= F(p-1, p)
            assert F(ones, total) == expected
            if frozen:
                assert squares == (2 if split else 0)
            elif split:
                assert F(squares, total) <= F(3, p*p)
            else:
                assert F(squares, total) == F(1, p*p)
    print("Complete local boxes", 12)


if __name__ == "__main__":
    squarefree_bound()
    lattice_error()
    euler_bounds()
    counts()
    local_boxes()
