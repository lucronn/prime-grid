"""Odd primitive pentagonal rows, local swap and price of the auxiliary prime."""

from fractions import Fraction as F
from math import gcd, isqrt

from flint import fmpz

from quadratic_line_radius_strip_primitive_hecke import euler_product
from quadratic_line_radius_strip_singular_hecke import divisor_mark
from quadratic_line_radius_strip_singular_homogeneous_margin import (
    A, EPS, L, LOG_HI, LOG_LO, V_HI, V_LO,
)
from quadratic_line_radius_strip_ternary_line import median
from structure import primes_through


PRIMES = (31, 79, 127, 223, 271, 367)


def check_row(p, j, previous):
    center = (p + 25) * p**(2*j)
    limit = isqrt(center - 1)
    series = None
    if p <= 127 and j <= 1:
        series = euler_product(center // 24, (1, 2, 4))
    full = {1: 0, 9: 0}
    diagonal = {1: 0, 9: 0}
    primitive = {1: 0, 9: 0}
    visits = marks = primes = half = deeper = 0
    for v in range(1, limit + 1, 2):
        if v % 3 == 0:
            continue
        residue = v*v % 16
        n = center - v*v
        bit = divisor_mark(n)
        full[residue] ^= bit
        if series is not None:
            assert bit == (series >> ((n - 7) // 24)) & 1
        rest = center - 2*v*v
        if rest > 0 and rest % 6 == 0:
            y = isqrt(rest // 6)
            diagonal[residue] += 6*y*y == rest and y % 2 == 1
        if v % p:
            primitive[residue] ^= bit
            if residue == 9:
                visits += 1
                marks += bit
                prime = int(fmpz(n).is_prime())
                assert prime <= bit
                primes += prime
                half ^= bit * (2*n > center)
                deeper ^= bit * (n % 32 == 31)
    assert full == {r: value % 2 for r, value in diagonal.items()}
    b = center // 8
    if b % 8 in (5, 7):
        assert diagonal[1] == diagonal[9]
    else:
        assert sum(full.values()) == (isqrt(b)**2 == b)
    if j:
        assert full == previous
        assert primitive == {1: 0, 9: 1}
        print("p,j,center,full,visits,primes,composite marks,half,mod32",
              p, j, center, full, visits, primes, marks - primes, half, deeper)
    return full


def local():
    counts = {}
    for q in primes_through(251):
        if q < 5:
            continue
        squares = {x*x % q for x in range(1, q)}
        good = [z for z in range(1, q)
                if (z + 25) % q not in squares | {0}
                and (z*z*(z + 25) - 1) % q in squares]
        assert good
        counts[q] = len(good)
        # Dropping at most four roots loses at most two from the weighted sum.
        assert q - 8 - 4*len(good) <= 0 or (q - 8 - 4*len(good))**2 <= 25*q
    print("Local choices through 41, total through 251",
          {q: n for q, n in counts.items() if q <= 41}, sum(counts.values()))

    pairs = 0
    for p in PRIMES:
        center = p*p*(p + 25)
        for modulus in (16, 32, 64, 128):
            odds = range(1, modulus, 2)
            possible = {6*y*y % modulus for y in odds}
            for v in odds:
                for x in odds:
                    pairs += 1
                    assert ((center - v*v - x*x) % modulus in possible) == (
                        v*v % 16 == x*x % 16)
    print("Ordered local pairs", pairs)


def costs():
    h = 110_730_936
    assert 3*h == L + 1 and 3*A - 2 > L + 2
    assert 48_574_167 + 5 + 2*28 - h//2 < -6_790_000
    assert L//2 - (A + 2 + 48_574_161) == 11_295
    low = (1-EPS)/(V_HI*(h+1)*LOG_HI)
    high = (1+EPS)/(V_LO*h*LOG_LO)
    trials = median(high), median(low)
    seconds = F(2*h*(h+1), 8*320*10**9)
    year = 365*86400
    print("Auxiliary rates,trials,seconds allowed,traffic seconds,traffic years",
          float(low), float(high), trials, year/trials[0], float(seconds),
          float(seconds*trials[0]/year))


if __name__ == "__main__":
    prior = {}
    for p in PRIMES:
        assert p % 48 == 31 and fmpz(p).is_prime() and gcd(5, p) == 1
        prior[p] = check_row(p, 1, check_row(p, 0, None))
    for p in PRIMES[:2]:
        check_row(p, 2, prior[p])
    local()
    costs()
