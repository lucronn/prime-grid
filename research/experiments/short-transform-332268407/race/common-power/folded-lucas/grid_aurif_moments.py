"""Finite integer checks for the minimum-a layer of the cubic moment proof."""

from math import comb
from time import process_time

import numpy as np


WIDTH = 221
MASK = 2**64 - 1


def signatures(low, high, cubes):
    """Return v2(S1) and S3/odd(S1)^3 modulo 2^64, element by element."""
    # S1 = low + 2^32 * high modulo 2^96. The carry is still in low.
    assert np.all(low % 2**32)
    powers = 1 << np.arange(32, dtype=np.uint64)
    valuations = np.searchsorted(powers, low & -low).astype(np.uint64)
    odd = (low >> valuations) + (high << (32 - valuations))
    assert np.all(odd % 2 == 1)
    # The odd part is its own inverse modulo 8. Each lift doubles precision.
    inverse = odd
    for _ in range(5):
        inverse = inverse * (2 - odd * inverse)
    assert np.all(odd * inverse == 1)
    return valuations, cubes * inverse * inverse * inverse


def check_scalar(values, valuation, signature):
    """Spot-check the vectorized arithmetic with unbounded Python integers."""
    total = sum(values)
    low_bit = total & -total
    assert low_bit == 1 << int(valuation)
    inverse = pow(total // low_bit, -1, 2**64)
    expected = sum(x**3 for x in values) * inverse**3 % 2**64
    assert expected == int(signature)


def verify():
    # Keep 32 spare bits for exact division by the power of two in S1.
    values = [pow(5, 625 * i, 2**96) for i in range(WIDTH)]
    low = np.array([x % 2**32 for x in values], dtype=np.uint64)
    high = np.array([x >> 32 for x in values], dtype=np.uint64)
    squares = np.array([x**2 & MASK for x in values], dtype=np.uint64)
    cubes = np.array([x**3 & MASK for x in values], dtype=np.uint64)

    j, k = np.triu_indices(WIDTH)
    square_pairs = squares[j] + squares[k]
    assert len(square_pairs) == comb(WIDTH + 1, 2) == 24531
    assert np.unique(square_pairs).size == len(square_pairs)

    pair_low = low[j] + low[k]
    pair_high = high[j] + high[k]
    pair_cubes = cubes[j] + cubes[k]
    records = np.empty(comb(WIDTH + 2, 3), dtype=np.uint64)
    offset = 0
    max_valuation = 0
    for i in range(WIDTH):
        # One row for each (0, i, j, k) with i <= j <= k.
        start = j.searchsorted(i)
        valuations, row = signatures(
            pair_low[start:] + low[i] + 1,
            pair_high[start:] + high[i],
            pair_cubes[start:] + cubes[i] + 1,
        )
        end = offset + len(row)
        records[offset:end] = row
        offset = end
        peak = int(valuations.argmax())
        max_valuation = max(max_valuation, int(valuations[peak]))
        indices = (0, i, j[start + peak], k[start + peak])
        check_scalar([values[h] for h in indices], valuations[peak], row[peak])

    assert offset == len(records) == 1823471
    assert max_valuation == 24
    records.sort()
    assert np.all(records[1:] != records[:-1])
    print("Distinct normalized signatures", len(records))
    print("Largest v2(S1)", max_valuation)
    print("Distinct square pair sums", len(square_pairs))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    start = process_time()
    verify()
    print("CPU seconds", process_time() - start)
