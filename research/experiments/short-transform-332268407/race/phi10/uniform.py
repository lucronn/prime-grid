"""Verify a supplied order certificate for Phi_10(B^M) in the proved ranges."""

from math import prod
from operator import index

from flint import fmpz

M = 1 << 20


def prime_support(base):
    """Check the scope of the descent and the entire factorization of B."""
    base = index(base)
    if base < 2 or base >= 1 << 84 or base % 2:
        raise ValueError("expected an even base below 2^84")
    factors = fmpz(base).factor()
    if prod(p**e for p, e in factors) != base or not all(
        p.is_prime() and e > 0 for p, e in factors
    ):
        raise ArithmeticError("base factorization failed")
    return tuple(int(p) for p, _ in factors)


def order_product(witness, modulus, order, primes):
    """Return zero on a failed sign, else the product testing the odd components."""
    if not 1 < witness < modulus:
        return fmpz(0)
    # One long power, then all checks use exponents at most rad(B).
    radical = prod(primes)
    residual = pow(fmpz(witness), order // radical, modulus)
    if pow(residual, radical // 2, modulus) != modulus - 1:
        return fmpz(0)
    test = fmpz(1)
    for p in primes:
        if p != 2:
            test = test * (pow(residual, radical // (2*p), modulus) + 1) % modulus
    return test


def full_order(witness, modulus, order, primes):
    """Certify exact order at every prime divisor given the prime support of order.

    The first congruence also checks prime powers in the modulus, so failure
    can be inconclusive even when all the orders modulo primes are correct.
    """
    test = order_product(witness, modulus, order, primes)
    return bool(test) and test.gcd(modulus) == 1


def verify_tenth(base, witness, *, power=M):
    """True proves primality. False means the supplied order check failed."""
    base, witness, power = index(base), index(witness), index(power)
    if power != M and not (power == 16 and base % 16 == 0 and base < 1 << 34):
        raise ValueError("outside the two proved exponent and base ranges")
    primes = prime_support(base)
    x = fmpz(base)**power
    square = x*x
    modulus = square * (square - x + 1) - x + 1
    # A nonzero product forces full order at one prime divisor. The
    # Phi_10 descent excludes even a single proper divisor 1 modulo X.
    return bool(order_product(witness, modulus, x, primes))
