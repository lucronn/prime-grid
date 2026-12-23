"""Independent Proth certificates and eighth-root screen for the 27-bit mask."""

import resource
from hashlib import sha256
from math import gcd, isqrt, prod
from time import process_time

import gmpy2
import numpy as np

from grid_knownresidual import exponents

ARCHIVE = (
    (82_589_933,)
    + (2281,) * 4
    + (3217,)
    + (23_209,) * 4
    + (44_497,) * 2
    + (132_049,) * 2
)
COEFF = (
    3203,
    4835,
    7901,
    251,
    1583,
    4781,
    131,
    467,
    305,
    215,
    131,
    6257,
    2243,
    425,
    221,
    1139,
    173,
    9977,
    5135,
    1205,
    329,
    845,
    173,
    2621,
    2261,
    3689,
    4853,
)
SPLIT = 14


def auxiliary():
    values = []
    for i, a in enumerate(COEFF):
        exponent = 2220 + 2 * i
        odd = 17 * a
        assert odd % 2 == 1 and odd < 2**exponent
        n = 1 + (odd << exponent)
        assert gmpy2.powmod(3, (n - 1) // 2, n) == n - 1
        values.append(n)
    print("Certified auxiliary primes with base 3", len(values))
    assert len(set(values)) == len(COEFF) == 27
    return values


def products(factors, p):
    values = np.ones(1 << len(factors), dtype=np.int32)
    for i, r in enumerate(factors):
        stop = 1 << i
        values[stop : 2 * stop] = values[:stop] * (r % p) % p
    return values


def check():
    assert set(ARCHIVE) <= set(exponents())
    aux = auxiliary()
    primes = [
        p for p in range(3, 4097, 2) if all(p % d for d in range(3, isqrt(p) + 1, 2))
    ]
    eligible = [p for p in primes if p % 8 == 1]
    assert len(eligible) == 133
    mask = np.full((1 << (27 - SPLIT), 1 << (SPLIT - 3)), 255, dtype=np.uint8)
    offsets = np.arange(1 << SPLIT, dtype=np.int32)
    byte = offsets >> 3
    bit = (1 << (offsets & 7)).astype(np.uint8)
    for p in eligible:
        base = 8 * prod(pow(2, s, p) - 1 for s in ARCHIVE) % p
        low = products(aux[:SPLIT], p) * base % p
        high = products(aux[SPLIT:], p)
        # For each primitive eighth root r toggle the bit in the row r / low.
        # Distinct roots exclude distinct high residues for a given low index.
        roots = [r for r in range(1, p) if pow(r, 4, p) == p - 1]
        assert len(roots) == 4 and np.all(low)
        inv = np.array([0] + [pow(u, -1, p) for u in range(1, p)], dtype=np.int32)[low]
        clear = np.full((p, mask.shape[1]), 255, dtype=np.uint8)
        for root in roots:
            np.bitwise_xor.at(clear, (inv * root % p, byte), bit)
        for i in range(0, len(high), 128):
            mask[i : i + 128] &= clear[high[i : i + 128]]
    assert mask.nbytes == 16 * 1024 * 1024
    total = int(np.bitwise_count(mask).sum())
    digest = sha256(mask).hexdigest()
    assert total == 62_708_625
    assert digest == "bff19146e9d4ab1bbb28a48d38737fc4256eee36d11815d06e09969b62b2ab36"
    print("Survivors", total, "SHA-256", digest)
    # Check bit orientation using direct arithmetic at all trial primes.
    modulus = 2 * prod(primes)
    fixed = 8 * prod(pow(2, s, modulus) - 1 for s in ARCHIVE) % modulus
    samples = [0, (1 << 27) - 1] + [1 << i for i in range(27)]
    samples += [(i * 10738163) % (1 << 27) for i in range(1, 65)]
    for subset in samples:
        x = fixed * prod(r for i, r in enumerate(aux) if subset >> i & 1)
        direct = gcd(pow(x, 4, modulus) + 1, modulus) == 1
        packed = (int(mask.flat[subset >> 3]) >> (subset & 7)) & 1
        assert packed == direct
    print("Direct checks", len(samples))


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (10, 11))
    start = process_time()
    check()
    print("CPU seconds", process_time() - start)
