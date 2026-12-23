"""Deterministic quarter-length certificates with an odd part in the required order."""

from math import isqrt, prod
from typing import NamedTuple

from flint import fmpz

from product import trace
from suffix import schedule, verify as verify_binary


class Plan(NamedTuple):
    bits: int
    odd: int
    probes: tuple[int, ...]
    excluded: bool


def plan(h, m, sign):
    """Require order divisible by odd * 2**bits. Factor only the odd multiplier."""
    if type(h) is not int or h <= 1 or h % 2 == 0:
        raise ValueError("expected an odd multiplier greater than one")
    if type(m) is not int or m < 4 or type(sign) is not int or sign not in (-1, 1):
        raise ValueError("expected m >= 4 and constant term +1 or -1")
    factors = fmpz(h).factor()
    if prod(p**e for p, e in factors) != h or not all(p.is_prime() for p, _ in factors):
        raise ArithmeticError("could not certify the multiplier factorization")

    s = m//4 + 1
    u = 1
    probes = []
    for prime, e in factors:
        p = int(prime)
        required = (e+2)//3
        u *= p**required
        probes.append(h // p**(e-required+1))

    excluded = sign == -1 and m % 2 == 0 and isqrt(h)**2 == h
    if u**3 == h:
        # Core cubes and the two exceptional second steps of the descent.
        special = 4*s-m == 1 and u-sign == 1 << (s-2)
        excluded = excluded or m % 3 == 0 or special
    return Plan(s, u, tuple(probes), excluded)


def full_match(h, sign, residue, modulus):
    if sign == 1:
        return pow(residue, h, modulus) == modulus-1
    return trace(residue, h, modulus) == 0


def odd_match(sign, residue, modulus, probes):
    """Test all prime divisors at once via a single gcd."""
    if sign == 1:
        tests = (pow(residue, e, modulus)+1 for e in probes)
    else:
        tests = (trace(residue, e, modulus) for e in probes)
    product = fmpz(1)
    for value in tests:
        product = product*value % modulus
    return product.gcd(modulus) == 1


def verify(h, m, sign, seed):
    """Check a single untrusted scalar (+1) or trace (-1). Only True proves primality."""
    spec = plan(h, m, sign)
    modulus = (fmpz(h) << m) + sign
    if not isinstance(seed, (int, fmpz)) or not 0 <= seed < modulus:
        raise ValueError("expected a canonical residue")
    if spec.excluded:
        return False
    residue = fmpz(seed)
    if sign == 1:
        for _ in range(spec.bits-1):
            residue = (residue*residue) % modulus
    else:
        for _ in range(spec.bits-2):
            residue = (residue*residue-2) % modulus
    return (full_match(h, sign, residue, modulus) and
            odd_match(sign, residue, modulus, spec.probes))


class Certificate(NamedTuple):
    mixed: bool
    seed: int


def fallback_bits(h, m):
    """For small inputs one may need the entire binary order to exclude divisors."""
    try:
        return schedule(m, h.bit_length()).order_bits
    except ValueError:
        if h >= (1 << m)-2:
            raise ValueError("multiplier too large for the full binary fallback") from None
        return m


def generate(h, m, sign):
    """Reference single-chain producer for the two search families."""
    spec = plan(h, m, sign)
    modulus = (fmpz(h) << m) + sign
    if modulus % 24 != (17 if sign == 1 else 7):
        raise ValueError("generator requires the search family's residue modulo 24")
    if spec.excluded:
        return None
    earlier = fallback_bits(h, m)
    offset = 1 if sign == 1 else 2
    subtract = 0 if sign == 1 else 2
    residue = fmpz(3 if sign == 1 else 4)
    for _ in range(m-earlier):
        residue = (residue*residue-subtract) % modulus
    old = residue
    for _ in range(earlier-spec.bits):
        residue = (residue*residue-subtract) % modulus
    new = residue
    for _ in range(spec.bits-offset):
        residue = (residue*residue-subtract) % modulus
    if not full_match(h, sign, residue, modulus):
        return None
    if odd_match(sign, residue, modulus, spec.probes):
        return Certificate(True, int(new))
    if sign == 1:
        seed = pow(old, h, modulus)
    else:
        seed = trace(old, h, modulus)
    return Certificate(False, int(seed))


def check(h, m, sign, certificate):
    if certificate.mixed:
        return verify(h, m, sign, certificate.seed)
    if plan(h, m, sign).excluded:
        return False
    if fallback_bits(h, m) < m:
        return verify_binary(h, m, sign, certificate.seed)
    # For this branch every prime divisor is at least 2**m-1 > sqrt(N).
    modulus = (fmpz(h) << m) + sign
    seed = certificate.seed
    if not isinstance(seed, (int, fmpz)) or not 0 <= seed < modulus:
        raise ValueError("expected a canonical residue")
    if sign == 1:
        return pow(fmpz(seed), 1 << (m-1), modulus) == modulus-1
    return trace(fmpz(seed), 1 << (m-2), modulus) == 0
