"""Additive, affine and multiplicative shift checks on the smooth grid."""

from collections import Counter
from itertools import combinations
from math import gcd, isqrt
from time import process_time

import numpy as np
from gmpy2 import f_mod_2exp, mpz

from grid_parallel_pelldiskmiddenserectmore import NEW, SIDE, digest, survivors

COUNT = 6_494_721
RADIX = (SIDE + 2) // 3
PERIOD = RADIX**2


def binary_rank(rows):
    pivots = [0] * SIDE
    for row in rows:
        while row:
            k = row.bit_length() - 1
            if not pivots[k]:
                pivots[k] = row
                break
            row ^= pivots[k]
    return sum(bool(pivot) for pivot in pivots)


def class_product(rows, row_residue, col_residue):
    """Pack a sparse class and its reflection in 24-bit digits."""
    data = b"".join(row.to_bytes(SIDE // 8, "little") for row in rows[row_residue::3])
    bits = np.unpackbits(np.frombuffer(data, dtype=np.uint8), bitorder="little")
    block = bits.reshape(-1, SIDE)[:, col_residue::3]
    digits = np.zeros((PERIOD, 3), dtype=np.uint8)
    square = digits[:, 0].reshape(RADIX, RADIX)
    square[: block.shape[0], : block.shape[1]] = block
    del block, bits, data, square
    forward = mpz.from_bytes(digits, "little")
    digits[1:, 0] = digits[:0:-1, 0]
    reflected = mpz.from_bytes(digits, "little")
    del digits
    product = forward * reflected
    del forward, reflected
    width = 24 * PERIOD
    return f_mod_2exp(product, width) + (product >> width)


def displacement_sum(rows, index):
    """Independently check every linear shift represented by one cyclic bin."""
    total = 0
    col = index % RADIX
    for dx in (col, col - RADIX):
        row = ((index - dx) // RADIX) % RADIX
        for dy in (row, row - RADIX):
            if abs(dx) >= RADIX or abs(dy) >= RADIX:
                continue
            assert (dx + RADIX * dy) % PERIOD == index
            x, y = (3 * dx, 3 * dy) if dy >= 0 else (-3 * dx, -3 * dy)
            overlap = sum(
                ((r << x if x >= 0 else r >> -x) & s).bit_count()
                for r, s in zip(rows, rows[y:])
            )
            print("Contributing displacement and overlap", 3 * dx, 3 * dy, overlap)
            total += overlap
    return total


def dilation_test(rows):
    columns = [sum(1 << k for k in range(j, SIDE, 3)) for j in range(3)]
    groups = [
        [sum((row & mask).bit_count() for row in rows[i::3]) for mask in columns]
        for i in range(3)
    ]
    print("Counts by row and column modulo three", groups)
    assert sum(map(sum, groups)) == COUNT < 2**24
    different_class = max(
        sum(
            min(groups[i][j], groups[(i + a) % 3][(j + b) % 3])
            for i in range(3)
            for j in range(3)
        )
        for a in range(3)
        for b in range(3)
        if a or b
    )
    print("Upper bound for class changes", different_class)

    # The total population bounds each coefficient even after cyclic folding.
    folded = mpz(0)
    for i in range(3):
        for j in range(3):
            if groups[i][j]:
                folded += class_product(rows, i, j)
    raw = np.frombuffer(folded.to_bytes(3 * PERIOD, "little"), dtype=np.uint8)
    counts = raw[2::3].astype(np.uint32)
    counts <<= 8
    counts += raw[1::3]
    counts <<= 8
    counts += raw[::3]
    assert counts[0] == COUNT
    assert int(counts.sum()) == sum(n * n for group in groups for n in group)
    assert np.array_equal(counts[1:], counts[:0:-1])
    peak = 1 + int(counts[1:].argmax())
    highest = int(counts[peak])
    print(
        "Cyclic maximum, first index, multiplicity",
        highest,
        peak,
        int((counts == highest).sum()),
    )
    assert displacement_sum(rows, peak) == highest
    bound = max(different_class, highest)
    assert 2 * bound < COUNT
    print("Lower bound on output support", 2 * (COUNT - bound))


def small_controls():
    grid = sorted(16**i * 81**j for i in range(18) for j in range(18))
    differences = {v - u for u, v in combinations(grid, 2)}
    assert len(differences) == len(grid) * (len(grid) - 1) // 2
    print("Distinct positive differences", len(differences))
    grid = sorted(16**i * 81**j for i in range(5) for j in range(5))
    pairs = list(combinations(grid, 2))
    matches = Counter()
    for u, v in pairs:
        for a, b in pairs:
            divisor = gcd(v - u, b - a)
            denominator = (v - u) // divisor
            numerator = (b - a) // divisor
            for slope, first in [(numerator, a), (-numerator, b)]:
                intercept = denominator * first - slope * u
                if intercept:
                    matches[slope, intercept, denominator] += 1
    sizes = Counter()
    for count in matches.values():
        size = (1 + isqrt(1 + 8 * count)) // 2
        assert size * (size - 1) == 2 * count and size <= 33
        sizes[size] += 1
    print("Affine overlap sizes and map counts", sorted(sizes.items()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    rows = survivors()
    start = process_time()
    assert digest(rows) == NEW and sum(row.bit_count() for row in rows) == COUNT
    small_controls()
    rank = binary_rank(rows)
    assert rank == 5462
    print("Current binary rank", rank)
    dilation_test(rows)
    print(
        "Mask size, positive differences, affine cutoff",
        COUNT,
        COUNT * (COUNT - 1) // 2,
        COUNT // 33,
    )
    print("CPU seconds after screen", round(process_time() - start, 3))
