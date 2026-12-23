"""Cyclotomic Frobenius and strong tests at the 32 shifted grid positions."""
from fractions import Fraction
from itertools import product
from math import gcd
from random import Random

from flint import ctx, fmpz, nmod_poly

from grid_companion_projection import SHIFTS
from proth_binary_interval import COUNT, LIMIT


def degree(u):
    for d in (5, 3, 11):
        ell = 2*d + 1
        if u % ell not in (1, ell-1):
            return d
    raise ValueError("No field selected")


def orbit(i, ell):
    return min(i % ell, (-i) % ell)


def passes(n, modulus, coefficients):
    """Use the full cyclotomic polynomial to verify the real-subfield test."""
    d = len(coefficients)
    ell = 2*d + 1
    vector = [0] * ell
    target = [0] * ell
    for i, c in enumerate(coefficients, 1):
        vector[i] = vector[-i] = c
        target[n*i % ell] = target[-n*i % ell] = c
    poly = nmod_poly([1]*ell, modulus)
    return pow(nmod_poly(vector, modulus), n, poly) == nmod_poly(target, modulus) % poly


def exhaustive():
    """Count all vectors locally and independently compute the field formula."""
    total = 0
    for n, p, d in ((165, 3, 3), (165, 5, 3), (165, 11, 3), (429, 13, 3),
                    (45, 3, 3), (105, 3, 5), (105, 5, 5)):
        ell = 2*d + 1
        assert n % p == 0 and orbit(n, ell) > 1
        for modulus in (p, p*p) if n % (p*p) == 0 else (p,):
            hits = sum(passes(n, modulus, v) for v in product(range(modulus), repeat=d))
            if orbit(p, ell) == 1:
                expected = 1 + gcd(n**d - 1, p-1)
            else:
                j = next(j for j in range(1, d) if orbit(pow(p, j, ell), ell) == orbit(n, ell))
                expected = 1 + gcd(n//p - p**(j-1), p**d-1)
            assert hits == expected
            total += modulus**d
    print("Exhaustive local vectors", total)


def scaled():
    rng = Random(20261218)
    common = 5*7*11*23
    y = common**2 << 27
    tested = primes = false = 0
    for a in (5, 11, 23, 35, 77, 161):
        assert a % 6 == 5 and common % a == 0 and common**2//a < 1 << 27
        for u in SHIFTS[1:]:
            d = degree(u)
            n = y//a + u
            assert n % (2*d+1) == u % (2*d+1)
            prime = bool(fmpz(n).is_prime())
            result = passes(n, n, [rng.randrange(n) for _ in range(d)])
            assert result or not prime
            tested += 1
            primes += prime
            false += result and not prime
    print("Scaled positions, primes, composite passes", tested, primes, false)


def bounds():
    assert LIMIT > 2**25 and COUNT*len(SHIFTS[1:]) == 2**28
    frequencies = {}
    for u in SHIFTS[1:]:
        d = degree(u)
        ell = 2*d+1
        assert ell <= LIMIT and fmpz(d).is_prime() and fmpz(ell).is_prime()
        assert {orbit(pow(u, j, ell), ell) for j in range(d)} == set(range(1, d+1))
        frequencies[d] = frequencies.get(d, 0) + 1
    assert frequencies == {5: 26, 3: 4, 11: 2}
    for d in frequencies:
        rounds = (100 + d - 1)//d
        assert d*rounds >= 100
        assert 25*(d + rounds) >= 100
        assert 332_192_815//d > 101
        print("Degree, shifts, additional strong rounds", d, frequencies[d], rounds)
    # At most 37 independent integers reused across all positions.
    inflation = (1 + Fraction(1, 2**128))**37
    assert inflation * Fraction(1, 2**72) < Fraction(212, 10**24)
    print("Grid error bound", float(inflation / 2**72))


if __name__ == "__main__":
    ctx.threads = 1
    bounds()
    exhaustive()
    scaled()
