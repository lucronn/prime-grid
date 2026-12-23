"""Compute the allowed order factors at specific Mersenne exponents without a large power."""

from fractions import Fraction
from math import gcd, isqrt, prod
from time import process_time

import numpy as np
from flint import fmpz, fmpz_mod_poly_ctx, fmpz_poly

from principal_window import prime_table

PRIME_LIMIT = 1_010_000_000
POWER_LIMIT = 2_100_000_000
PRIMES = prime_table(isqrt(POWER_LIMIT))


def divisors(n):
    values = [1]
    for q, e in fmpz(n).factor():
        values = [d*int(q)**j for d in values for j in range(e + 1)]
    return sorted(values)


def max_divisors(limit):
    """Largest divisor count, sorted exponents on initial primes."""
    def visit(n, index, prev, count):
        best = (count, n)
        for e in range(1, prev + 1):
            n *= PRIMES[index]
            if n > limit:
                break
            best = max(best, visit(n, index + 1, e, count*(e + 1)))
        return best
    return visit(1, 0, limit.bit_length(), 1)


def universal():
    count, example = max_divisors(500_000_000)
    assert count == len(divisors(example)) == 1152
    wheel = PRIMES[:6]
    coefficient = 30*PRIME_LIMIT*prod(Fraction(r-1, r) for r in wheel)
    assert coefficient/77998 + 30*2**len(wheel) < 78000
    assert 78000 + 250_000_000//63000 + 2 < 82000
    assert 63000 + isqrt(250_000_000) + 4 < 82000
    assert 2**30 < POWER_LIMIT < 2**31 and PRIME_LIMIT < 2**30
    total = 30 + count*41000 + 31*len(PRIMES)
    print("Most divisors, example, prime powers charged, uniform bits",
          count, example, len(PRIMES), total)


def product_factors(d, limit):
    """Extract all primes of order d via blocks of integers of the form kd+1."""
    modulus = int(fmpz_poly.cyclotomic(d)(2))
    common = gcd(d, modulus)
    while common > 1:
        modulus //= common
        common = gcd(d, modulus)
    if modulus <= 1:
        return set()
    if modulus.bit_length() <= 72:
        return {int(q) for q, _ in fmpz(modulus).factor() if q <= limit}
    steps = (limit-1)//d
    size = isqrt(steps) + 1
    ring = fmpz_mod_poly_ctx(modulus)
    factors = [ring([1+d*j, 1]) for j in range(1, size+1)]
    while len(factors) > 1:
        level = [factors[j-1]*factors[j] for j in range(1, len(factors), 2)]
        if len(factors) % 2:
            level.append(factors[-1])
        factors = level
    starts = range(0, steps, size)
    outputs = factors[0].multipoint_evaluate([d*k for k in starts])
    found = set()
    for k, value in zip(starts, outputs, strict=True):
        if gcd(int(value), modulus) == 1:
            continue
        for j in range(k+1, min(k+size, steps)+1):
            r = 1 + j*d
            if modulus % r == 0 and fmpz(r).is_prime():
                found.add(r)
    return found


def scan(d, limit):
    """Strike small divisors and test the remaining progression in unsigned arithmetic."""
    steps = (limit-1)//d
    if not steps:
        return set()
    keep = np.ones(steps + 1, dtype=bool)
    keep[0] = False
    for q in PRIMES:
        if q > min(isqrt(limit), 1024, max(20, steps)):
            break
        if d % q:
            first = -pow(d, -1, q) % q
            if d*first + 1 == q:
                first += q
            keep[first::q] = False
    r = np.flatnonzero(keep).astype(np.uint64)*d + 1
    assert limit < 2**31
    state = np.ones_like(r)
    for bit in bin(d)[2:]:
        state = state*state % r
        if bit == "1":
            state = state*2 % r
    checks = [d//int(q) for q, _ in fmpz(d).factor()]
    return {int(v) for v in r[state == 1] if fmpz(int(v)).is_prime()
            and all(pow(2, e, int(v)) != 1 for e in checks)}


def odd_bound(p, limit, cap, split):
    parts = []
    for d in divisors(p-1):
        hits = product_factors(d, limit) if d <= split else scan(d, limit)
        for r in sorted(hits):
            assert r <= limit and fmpz(r).is_prime() and pow(2, d, r) == 1
            assert all(pow(2, d//int(q), r) != 1 for q, _ in fmpz(d).factor())
            power = r
            while power*r <= cap and pow(2, p-1, power*r) == 1:
                power *= r
            parts.append(power)
    odd = prod(parts)
    assert pow(2, p-1, odd) == 1 % odd
    return odd, parts


def controls():
    count = 0
    sample = prime_table(30_000)[1:]
    for d in [1, 2, 3, 6, 9, 13, 31, 67, 79, 101, 137, 158, 231, 409, 1024, 1900]:
        expected = {r for r in sample if pow(2, d, r) == 1
                    and all(pow(2, k, r) != 1 for k in divisors(d)[:-1])}
        assert product_factors(d, 30_000) == scan(d, 30_000) == expected
        count += len(sample)
    for p in prime_table(150)[1:]:
        odd, _ = odd_bound(p, 1000, 4096, 70)
        expected = 1
        for r in prime_table(1000)[1:]:
            v = 1
            while v*r <= 4096 and ((1 << (p-1))-1) % (v*r) == 0:
                v *= r
            expected *= v
        assert odd == expected
    print("Independent order comparisons", count)


def run():
    universal()
    controls()
    for p in (136_279_841, 332_268_407, 337_223_773):
        assert fmpz(p).is_prime()
        start = process_time()
        odd, powers = odd_bound(p, PRIME_LIMIT, POWER_LIMIT, 2048)
        print("Exponent, order bits, seconds, odd prime powers",
              p, odd.bit_length()+30, round(process_time()-start, 4), powers)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run the verification with assertions enabled")
    run()
