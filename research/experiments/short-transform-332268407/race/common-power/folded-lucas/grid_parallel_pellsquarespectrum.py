"""Test low-frequency approximations of the positive square at individual addresses."""

from math import factorial, gcd
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_parallel_pellpositivesquare import BITS, code
from grid_strip_holdout import small_primes


def bounds():
    """Check the prime-scale interval, harmonic degree and sieve error margins."""
    assert BITS == 332_192_835
    degree = BITS // 4 - 4810
    length = BITS - BITS // 4 + 4800
    peak = (1 << 80) + 13
    assert fmpz(peak).is_prime() and peak.bit_length() < length
    assert degree + length + 10 == BITS
    assert length + 5 < BITS - 35
    # Cauchy plus the polynomial growth bound gives |F'| <= 100 H.
    assert 100 * 4 < 1024
    assert 35 * 694 < 25 * 1000 and (BITS * 694) // 1000 + 2 < 2**28
    assert 96 * (2**28) ** 2 + 2 < 2**64
    # Use the first omitted even term to lower bound the truncated sieve density.
    assert 50**256 * 2**200 < factorial(256)
    assert (255 * 36 + 1) == 9181
    error = (BITS + 1) // 2 + 64 + 9181
    main = 2 * length - BITS - 72
    assert main > error + 1
    assert 2 * BITS - 4 > 2 * code(peak) + 4
    print("Log2 degree, interval, pair count lower bound", degree, length, main - 1)


def fejer(bits, order, cutoff):
    """Use a nonnegative trigonometric polynomial centered at the first allowed x."""
    modulus = 1 << bits
    values = np.arange(modulus)
    active = (values > cutoff) & (20 * values < 3 * modulus) & (values % 2 == 1)
    for p in small_primes(cutoff):
        active &= values % p != 0
    active &= values % 3 != 0
    left = np.flatnonzero(active)
    peak = int(left[0])
    assert 2 * code(peak) < 2 * bits - 4
    weights = np.zeros(modulus)
    offset = (left - peak) / modulus
    weights[left] = (np.sinc(order * offset) / np.sinc(offset)) ** 2
    inverse = np.array([pow(int(x), -1, modulus) for x in left], dtype=np.int64)
    small = large = 0
    smallest = 1.0
    for n in range(5, 3 * modulus // 4, 2):
        if gcd(n, 6) != 1 or (3 * n >= modulus and n % 3 != 2):
            continue
        if not fmpz(n).is_prime():
            continue
        # Each coordinate is an independent signed modular product read.
        partner = n * inverse % modulus
        partner = np.minimum(partner, modulus - partner)
        products = weights[left] * weights[partner]
        if products.max() > 1 / 16:
            large += 1
        else:
            small += 1
        smallest = min(smallest, float(products.max()))
    assert small + large > 0
    print(
        "Bits, order, hard cutoff, primes, max product > 1/16, smallest maximum",
        bits,
        order,
        cutoff,
        small + large,
        large,
        smallest,
    )
    return large, small


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    bounds()
    for order, expected in ((4, 2028), (8, 2028), (16, 2024), (32, 1323), (64, 295), (128, 13)):
        large, small = fejer(15, order, 13)
        assert large == expected and small + large == 2028
    print("CPU seconds", process_time() - start)
