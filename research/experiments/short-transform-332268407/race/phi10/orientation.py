"""A fixed starting rule and a short final comparison for Phi_10(B^M)."""

from math import prod
from operator import index

from flint import fmpz

from uniform import M, prime_support


def target_exponent(base, level):
    """Return j in [0,5H) for the prime-predicted residue B^j."""
    h = 1 << level
    if level < 4 or base <= 0 or base % (4*h) or base % 3 == 0:
        raise ValueError("require level >= 4, 4H dividing the base and 3 coprime to it")
    quotient = (pow(3, h//4, 5*h*h) - 1) // h
    sign_shift = 5*h//2 if base % 3 == 1 else 0
    return (sign_shift - quotient) % (5*h)


def seed(base, level, modulus):
    """Evaluate the five-term seed at a candidate or a known factor."""
    z = pow(base, (1 << level)//16, modulus)
    return (1 + z**4 - z**5 + z**6 + z**10) % modulus


def endpoint_product(base, level, j, odd_primes, modulus, value):
    """Check B^j of exact order H, returning the product of odd-order differences."""
    h = 1 << level
    if j % 5 or not j % 2:
        raise ValueError("the target exponent must be an odd multiple of five")
    odd_primes = tuple(odd_primes)
    d = prod(odd_primes)
    if pow(value, d, modulus) != pow(base, j, modulus):
        return fmpz(0)
    product = fmpz(1)
    for p in odd_primes:
        # The unique p-th root in the H-subgroup has this small exponent.
        exponent = (j * pow(p, -1, h)) % (5*h)
        difference = pow(value, d//p, modulus) - pow(base, exponent, modulus)
        product = product * difference % modulus
    return product


def check_endpoint(base, level, odd_primes, modulus, value):
    """Verify the original five-term endpoint and each odd order component."""
    j = target_exponent(base, level)
    product = endpoint_product(base, level, j, odd_primes, modulus, value)
    return bool(product) and product.gcd(modulus) == 1


def verify_oriented(base, witness):
    """Verify a supplied residue at M=2^20, returning True only for a prime."""
    base, witness = index(base), index(witness)
    odd_primes = tuple(p for p in prime_support(base) if p != 2)
    level = M.bit_length()
    target_exponent(base, level)
    x = fmpz(base)**M
    n = x * (x-1) * (x*x+1) + 1
    if not 1 < witness < n:
        return False
    value = pow(fmpz(witness), x // (prod(odd_primes) << level), n)
    return check_endpoint(base, level, odd_primes, n, value)
