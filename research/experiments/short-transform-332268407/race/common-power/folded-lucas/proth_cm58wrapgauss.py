"""Dyadic Gaussian masks, surviving supports and a prime-bit coefficient."""

from collections import Counter
from math import isqrt
from time import process_time

import numpy as np
from flint import ctx, fmpz


EXPONENT = 332_192_807
SIZE = 1 << 26
FIRST = 3073
WIDTH = 25
LAST = 37
BOUND = 1 << WIDTH
WITNESSES = (58_853_637, 52_993_582)
SMALL_FACTOR = 33_554_473


def compatible_cofactors():
    """Enumerate allowed set bits in m-1 above the sieve threshold."""
    assert 2*LAST+1 >= 3*WIDTH
    low_mask = BOUND-2
    for pattern in range(1, 1 << (2*WIDTH-1-LAST)):
        high = pattern << (LAST+1)
        mandatory = 0
        for shift in range(WIDTH, LAST+1):
            mandatory |= high >> shift
        assert mandatory & low_mask == mandatory
        fixed = high | mandatory | 1
        free = low_mask ^ mandatory
        subset = free
        while True:
            yield fixed | subset
            if not subset:
                break
            subset = (subset-1) & free


def rule_out_exceptions():
    counts = Counter()
    for m in compatible_cofactors():
        assert BOUND < m < BOUND**2
        counts["allowed"] += 1
        prime = fmpz(m)
        if not prime.is_prime():
            continue
        counts["primes"] += 1
        target = -pow(29*pow(2, EXPONENT, m), -1, m) % m
        if pow(target, (m-1)//2, m) != 1:
            continue
        counts["split"] += 1
        root = int(fmpz(target).sqrtmod(prime))
        assert root**2 % m == target
        assert FIRST+6*(SIZE-1) < m
        for s in (root, m-root):
            index, remainder = divmod(s-FIRST, 6)
            assert remainder or not 0 <= index < SIZE
    print("Exceptional cofactors", dict(counts))


def check_width_bound():
    """Find the least factor of two concrete entries without building n."""
    assert fmpz(SMALL_FACTOR).is_prime()
    for index in WITNESSES:
        multiplier = 29*(FIRST+6*index)**2
        assert (multiplier*pow(2, EXPONENT, SMALL_FACTOR)+1) % SMALL_FACTOR == 0
    limit = SMALL_FACTOR-1
    sieve = bytearray(b"\x01")*(limit//2)
    sieve[0] = 0
    for p in range(3, isqrt(limit)+1, 2):
        if sieve[p//2]:
            first = p*p//2
            sieve[first::p] = bytes((len(sieve)-first+p-1)//p)
    sieve = np.frombuffer(sieve, dtype=np.uint8)
    count = 0
    for low in range(0, len(sieve), 2**17):
        primes = 2*(low+np.flatnonzero(sieve[low:low+2**17]))+1
        assert primes.dtype.itemsize == 8
        count += primes.size
        power = np.full_like(primes, 2)
        for digit in bin(EXPONENT)[3:]:
            power *= power
            if digit == "1":
                power *= 2
            power %= primes
        for index in WITNESSES:
            s = (FIRST+6*index) % primes
            assert np.all((1+((29*s*s) % primes)*power) % primes)
    print("Odd prime checks per witness", count, "least prime", SMALL_FACTOR)


def multiply(bits, shifts):
    for shift in shifts:
        bits ^= bits << shift
    return bits


def divide(bits, shift, mask):
    while shift < mask.bit_length():
        bits ^= (bits << shift) & mask
        shift *= 2
    return bits


def gaussian_product(n, ks):
    """Ordinary polynomial via exact division, checked by multiplying back."""
    numerator = 1
    denominators = [3]
    for k in ks:
        numerator = multiply(numerator, range(n-k, n))
        denominators.extend(range(1, k+1))
    degree = sum(k*(n-1-k) for k in ks)-3
    mask = (1 << (degree+1))-1
    value = numerator & mask
    for shift in denominators:
        value = divide(value, shift, mask)
    assert value.bit_length() == degree+1
    assert multiply(value, denominators) == numerator
    return value


def fold(bits, n):
    mask = (1 << n)-1
    result = 0
    while bits:
        result ^= bits & mask
        bits >>= n
    return result


def polynomial_controls():
    counts = Counter()
    for n in range(17, 1026, 48):
        expected = multiply(1, range(1, n))
        primitive = fold(expected, n)
        trace = fold(multiply(1, [j for j in range(1, n) if j != n-3]), n)
        prime_power = len(fmpz(n).factor()) == 1
        assert (trace >> 1) & 1 == prime_power
        for w in range(2, 6):
            if (n-1) % (1 << (2*w-1)):
                continue
            if any(n % j == 0 for j in range(3, 2**w, 2)):
                continue
            shifts = range(w, 2*w)
            ks = [(n-1) >> j for j in shifts]
            product = gaussian_product(n, ks)
            shift = sum(k*(k+1)//2 for k in ks) % n
            assert fold((product ^ (product << 3)) << shift, n) == primitive
            assert fold(product << (shift+3), n) == trace
            assert (fold(product, n) >> ((-2-shift) % n)) & 1 == prime_power
            if (n-1) % (1 << (4*w-1)) == 0:
                width = sum(k-((n-1) >> (2*j)) for j, k in zip(shifts, ks))
                assert shift == width//2
                assert product.bit_length()-1 == width*(n-1)-3
                residue = n-shift-2
                assert (product.bit_length()-1-residue)//n+1 == width-1
                counts["exact fold counts"] += 1
            counts["products"] += 1
            counts["composite with distinct primes"] += not prime_power
    print("Literal controls", dict(counts))


if __name__ == "__main__":
    ctx.threads = 1
    start_time = process_time()
    polynomial_controls()
    rule_out_exceptions()
    check_width_bound()
    print("CPU seconds", process_time()-start_time)
