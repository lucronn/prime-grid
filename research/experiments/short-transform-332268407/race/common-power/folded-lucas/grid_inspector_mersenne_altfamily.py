"""Bound depth and full-width cost of a primorial primality certificate."""

import resource
from math import ceil, gcd, isqrt, log, log1p, prod
from time import process_time

import numpy as np
from flint import fmpz

LIMIT = 76_800_000


def odd_primes():
    odd = np.ones(LIMIT // 2, dtype=bool)
    odd[0] = False
    for p in range(3, isqrt(LIMIT) + 1, 2):
        if odd[p // 2]:
            odd[p * p // 2 :: p] = False
    return np.flatnonzero(odd) * 2 + 1


def size_bound(primes):
    """Enclose log2 Q by counting primes in short intervals, including 2."""
    logs = [(i**512).bit_length() - 1 - 8 * 512 for i in range(256, 513)]
    lo = hi = 512
    work = 0
    for k in range(1, 27):
        a, b = primes.searchsorted([1 << k, 2 << k])
        count = int(b - a)
        work += 2 * k * count
        if k < 8:
            for q in primes[a:b]:
                lower = (int(q) ** 512).bit_length() - 1
                lo += lower
                hi += lower + 1
            continue
        edges = np.arange(256, 513, dtype=np.int64) << (k - 8)
        counts = np.diff(primes.searchsorted(edges))
        assert sum(counts) == count
        lo += int(counts @ np.array(logs[:-1])) + 512 * k * count
        hi += int(counts @ np.array(logs[1:])) + (512 * k + 1) * count
    return lo // 512, (hi + 511) // 512, work + len(primes) - 1


def simultaneous_power(value, q, n):
    """Compute y^q with two adjacent exponents, two products per internal layer."""
    low, high = value, value * value % n
    for bit in bin(q)[3:-1]:
        middle = low * high % n
        if bit == "0":
            low, high = low * low % n, middle
        else:
            low, high = middle, high * high % n
    assert q >= 3 and q % 2
    return low * high % n


def verify(n, primes, witnesses):
    if len(witnesses) != len(primes):
        return False
    terms = []
    for q, y in zip(primes, witnesses):
        if not 0 <= y < n or simultaneous_power(y, q, n) != 1:
            return False
        terms.append((y - 1) % n)
    while len(terms) > 1:
        pairs = [x * y % n for x, y in zip(terms[::2], terms[1::2])]
        if len(terms) % 2:
            pairs.append(terms[-1])
        terms = pairs
    return gcd(terms[0], n) == 1


def controls():
    tested = accepted = altered = 0
    for bound in (11, 17, 23, 29):
        primes = [q for q in range(3, bound + 1, 2) if fmpz(q).is_prime()]
        Q = 2 * prod(primes)
        for j in range(1, 512, 2):
            n = 1 + Q * Q * (Q - j)
            witnesses = []
            for q in primes:
                for base in range(2, 34):
                    y = pow(base, (n - 1) // q, n)
                    if y != 1:
                        break
                assert simultaneous_power(y, q, n) == pow(y, q, n)
                witnesses.append(y)
            result = verify(n, primes, witnesses)
            assert result == fmpz(n).is_prime()
            tested += 1
            accepted += result
            if result:
                for i in range(len(primes)):
                    saved = witnesses[i]
                    witnesses[i] = 1
                    assert not verify(n, primes, witnesses)
                    witnesses[i] = saved
                    altered += 1
    print("Controls, primes, altered rejections", tested, accepted, altered)


def scale():
    primes = odd_primes()
    assert 2**26 < primes[-1] < 2**27
    lo, hi, work = size_bound(primes)
    assert (lo, hi) == (110_772_449, 110_799_522)
    assert 10**500 < 2**1661 and 3 * lo - 1 > 1661 * 200_000
    q_count = int(primes.searchsorted(1 << 26)) + 1
    assert 26 * q_count < lo - 1
    print(
        "Odd primes, last, log bounds for Q, products",
        len(primes),
        primes[-1],
        lo,
        hi,
        work,
    )
    print("Depth-26 prime count and order log cap", q_count, 26 * q_count)
    bits = 3 * lo - 1
    minimum = bits // (27 * 3) + 1
    print("Minimum witnesses at depth 27", minimum)
    print(
        "Fixed-width bytes, minimum and actual lower bounds",
        minimum * bits // 8,
        len(primes) * bits // 8,
    )

    # Independent rough-number forecast, separate from the proof.
    survival = float(np.prod(1 - 1.0 / primes)) / 2
    print("Independent model, primorial survival", survival)
    for length in (3 * lo - 1, 3 * hi):
        chance = 1 / (survival * length * log(2))
        median = ceil(-log(2) / log1p(-chance))
        print(
            "Bit endpoint, median tests, seconds each",
            length,
            median,
            365 * 86400 / median,
        )


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (2, 3))
    start = process_time()
    controls()
    scale()
    print("CPU seconds", process_time() - start)
