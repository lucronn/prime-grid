"""Independent product screens and Pocklington checks for the reduced profiles."""
from math import isqrt, prod

import numpy as np
from gmpy2 import gcd, mpz, powmod

from gfn_family_four_yield_check import BASES, prime, target


def inputs(start, stop):
    powers = set()
    for base in range(2, isqrt(stop-1)+1):
        power = base*base
        while power < stop:
            powers.add(power)
            power *= base
    for z in range(start+1, stop, 2):
        if z % 3 and z not in powers:
            yield z


def screen(n, start, stop):
    cut = 128*4*n
    # 4z^4 has order 2n modulo a prime divisor. It is a square, so
    # 4n divides q-1, making 2 a square and 4z^4 a fourth power.
    primes = [q for q in range(1+8*n, 8*cut+1, 8*n) if prime(q)]
    common = prod((q for q in primes if q <= cut), start=mpz(1))
    extra = prod((q for q in primes if q > cut), start=mpz(1))
    rows, survives = [], []
    for z in inputs(start, stop):
        m = target(z, n)
        if gcd(m, common) == 1:
            rows.append(z)
            survives.append(gcd(m, extra) == 1)
    return np.array(rows, dtype=np.int64), np.array(survives, dtype=bool)


def odd_prime_divisors(z):
    for q in range(3, isqrt(z)+1, 2):
        if q*q > z:
            break
        if z % q == 0:
            yield q
            while z % q == 0:
                z //= q
    if z > 1:
        yield z


def certify(z, n):
    m = target(z, n)
    period = m-1
    if powmod(2, period//2, m) != 1:  # Euler at m = 1 mod 8.
        return False
    # Witnesses for all odd prime divisors force z^(4n) > sqrt(m)
    # to divide r-1 for every prime r dividing m.
    for q in odd_prime_divisors(z):
        exponent = period//q
        for base in BASES:
            x = powmod(base, exponent, m)
            if x == 1:
                continue
            if powmod(x, q, m) != 1 or gcd(x-1, m) != 1:
                return False
            break
        else:
            raise ArithmeticError(f"Unresolved Pocklington witness for {n=}, {z=}, {q=}")
    return True


def verify(n, values, deep, labels, start, stop):
    if n not in (2, 4):
        raise ValueError("Expected n = 2 or 4")
    rows, survives = screen(n, start, stop)
    np.testing.assert_array_equal(values, rows, strict=True)
    np.testing.assert_array_equal(deep, survives, strict=True)
    proved = np.zeros_like(survives)
    for i in np.flatnonzero(survives):
        proved[i] = certify(int(rows[i]), n)
    np.testing.assert_array_equal(labels, proved, strict=True)
