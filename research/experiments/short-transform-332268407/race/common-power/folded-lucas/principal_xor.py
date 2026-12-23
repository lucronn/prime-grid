"""A short checksum of prime powers from quadratic residues, with exact controls."""

from itertools import product
from math import exp, expm1, log1p, prod
from time import process_time

import numpy as np
from flint import fmpz

from proth_diffusion_filter import ELIGIBLE, PROOF, SETUP, YEAR
from proth_eta import EXPONENT
from proth_rough import GAMMA


def direct(n, bits):
    """Scalar parity for every dyadic threshold, using no factorization."""
    result = 0
    for x in range(1, (n+1)//2):
        for residue in (x*x % n, (-3*x*x) % n):
            result ^= residue ^ (residue-1)
    return result & ((1 << bits)-1)


def blocked(n, bits):
    """Use bounded int64 blocks only for the small timing controls."""
    assert n % 6 == 5 and n < (1 << 31)
    stop = (n+1)//2
    total = 0
    for lo in range(1, stop, 65536):
        x = np.arange(lo, min(lo+65536, stop), dtype=np.int64)
        a = x*x % n
        b = (-3*a) % n
        total ^= int(np.bitwise_xor.reduce((a ^ (a-1)) ^ (b ^ (b-1))))
    return total & ((1 << bits)-1)


def factored(factors, bits):
    """Independent oracle. The selected powers have odd count for n = 2 mod 3."""
    total = 1
    for p, e in factors:
        if p % 3 == 2:
            for i in range(1, e+1):
                total ^= p**i
    return total & ((1 << bits)-1)


def oracle(n):
    return [(int(p), e) for p, e in fmpz(n).factor()]


def small_controls():
    count = repeated = semis = 0
    for n in range(5, 10001, 6):
        factors = oracle(n)
        value = blocked(n, 16)
        assert value == factored(factors, 16)
        if n <= 2000:
            assert value == direct(n, 16)
        count += 1
        repeated += any(e > 1 for p, e in factors)
        if len(factors) == 2 and all(e == 1 for p, e in factors):
            p, q = (p for p, e in factors)
            assert value+1 == (p if p % 3 == 2 else q)
            semis += 1
    print("general controls, repeated, semiprimes", count, repeated, semis)


def timing():
    for m in (7, 9, 11, 13, 15, 17):
        # Use a limited prefix, including even multipliers, just as at full size.
        labels = [1+(k << m) for k in range(2, 51, 3)]
        start = process_time()
        values = [blocked(n, m) for n in labels]
        cost = process_time()-start
        start = process_time()
        for _ in range(500):
            primes = [pow(3, (n-1)//2, n) == n-1 for n in labels]
        proof = (process_time()-start)/500
        for n, value, prime in zip(labels, values, primes):
            assert factored(oracle(n), m) == value
            assert bool(fmpz(n).is_prime()) == prime
            assert not prime or not value
        print("m, inputs, primes, passes, checksum/proof ms", m, len(labels),
              sum(primes), values.count(0), round(1000*cost, 4), round(1000*proof, 5))


def planted(bits):
    """Construct a semiprime with a zero checksum, then check the Proth witness."""
    m = 131
    assert bits <= 64
    p = next(1+(a << bits) for a in range(1, 5000)
             if (1+(a << bits)) % 3 == 2 and fmpz(1+(a << bits)).is_prime())
    start = pow(p, -1, 1 << m)
    q = next(start+(a << m) for a in range(1, 5000)
             if (start+(a << m)) % 3 == 1 and fmpz(start+(a << m)).is_prime())
    n = p*q
    k = (n-1) >> m
    assert n == 1+(k << m) and 0 < k < 1 << m and k % 3 == 2
    assert factored([(p, 1), (q, 1)], bits) == 0
    assert pow(3, (n-1)//2, n) != n-1
    print("constructed false positive m, k, p, q", m, k, p, q)


def exhaustive():
    """Count odd residue tuples with product one, solving for the final entry."""
    for size, bits in ((3, 9), (5, 5), (7, 4)):
        modulus = 1 << bits
        passes = unselected = total = 0
        for row in product(range(1, modulus, 2), repeat=size-1):
            z = 0
            for r in row:
                z ^= r
            passes += (z ^ pow(prod(row), -1, modulus)) == 1
            unselected += row[0] == 1
            total += 1
        assert unselected * (modulus//2) == total
        if size == 3:
            assert passes * 4**(bits-3) == total
        else:
            assert passes * 8**(bits-3) <= total * 5**(bits-3)
        print("tuples size, bits, passes all, passes one, total",
              size, bits, passes, unselected, total)


def model(bits):
    u = (EXPONENT+28)/34
    prime = exp(GAMMA)/u
    at_least_one = -expm1(ELIGIBLE*log1p(-prime))
    squarefree_error = ELIGIBLE*max(2.0**(1-bits), 4.0**(3-bits), (5/8)**(bits-3))
    repeated_error = ELIGIBLE/(1 << 34)
    allowance = (YEAR-SETUP-2*PROOF)/ELIGIBLE
    print("bits, modeled pool success, false pass allowance, repeat allowance, "
          "sufficient event, seconds", bits, at_least_one, squarefree_error,
          repeated_error, at_least_one-squarefree_error-repeated_error, allowance)


if __name__ == "__main__":
    small_controls()
    timing()
    planted(48)
    exhaustive()
    model(42)
    model(48)
    model(64)
