"""Check the quantum word-query bound for predicting a centered root bin."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from math import comb, isqrt


EXPONENT = 332_192_808


def walsh(values):
    """Unnormalized transform, leaving the nonbinary high digit alone."""
    result = values.copy()
    step = 1
    while step < len(result):
        for start in range(0, len(result), 2 * step):
            for i in range(start, start + step):
                a, b = result[i], result[i + step]
                result[i], result[i + step] = a + b, a - b
        step *= 2
    return result


def check_grid(p, m, bins, scale, offset, width):
    """Compare direct erased-word averages to a disjoint Walsh calculation."""
    assert all(p % d for d in range(2, isqrt(p) + 1))
    length = m // width
    size = 1 << (width * length)
    assert (p + 1) % size == 0 and scale % p
    # Store K times each component to keep all control arithmetic integral.
    grid = [[0] * (p + 1) for _ in range(bins)]
    for root in range(p):
        x = (scale * root**2 + offset) % p
        target = 2 * bins * min(root, p - root) // p
        for j, row in enumerate(grid):
            row[x] += bins * (target == j) - 1
    words = [((1 << width) - 1) << (w * width) for w in range(length)]
    degrees = [sum(bool(freq & word) for word in words) for freq in range(size)]
    energy = [0] * (length + 1)
    for row in grid:
        for start in range(0, p + 1, size):
            for degree, value in zip(degrees, walsh(row[start:start + size])):
                energy[degree] += value * value
    assert sum(energy) <= 2 * size * (p + 1) * bins**2
    checks = 0
    for r in range(1, length + 1):
        squared = 0
        for selection in combinations(words, r):
            mask = sum(selection)
            for row in grid:
                sums = defaultdict(int)
                for x, value in enumerate(row):
                    sums[x & ~mask] += value
                squared += sum(value * value for value in sums.values())
        weighted = sum(val * comb(length - d, r) for d, val in enumerate(energy))
        assert squared * size == weighted * (1 << (width * r))
        for degree in range(length - r + 1):
            assert sum(energy[:degree + 1]) * comb(length - degree, r) <= weighted
            checks += 1
    return checks


def target_bounds():
    # Worst translation error, using p > 2**(m+30) and K <= 2**16.
    r_max = 192_808
    assert 30 * r_max + 82 + 35_000_000 < (EXPONENT + 30) // 8
    # The root of the squared bound has a (1+1/p) normalization.
    # For all rows (1+1/p)^2 * (2 + 2**(wr-35M)) < 2.01.
    assert r_max < 35_000_000 - 12 and EXPONENT > 12
    assert (1 + Fraction(1, 4096))**2 * (2 + Fraction(1, 4096)) < Fraction(201, 100)
    q = 83_000_000
    d = 2 * q
    r = EXPONENT - 2 * d
    assert r == r_max
    exponent = Fraction(r * (r + 1), 4 * (EXPONENT - d))
    # ln(2) < 0.7 and 2.01 < 2**1.1, by elementary series / powers.
    x = Fraction(7, 10)
    assert 1 + x + x**2 / 2 + x**3 / 6 > 2
    assert Fraction(201, 100)**10 < 2**11
    assert exponent > x * Fraction(791, 10)
    print(f"{q:,} bit queries: absolute gap < 2^-39")
    length = EXPONENT // 64
    for r, bits in ((2, 41), (4, 85)):
        q = (length - r) // 2
        assert 64 * r <= r_max and length - 2 * q == r
        assert 201 * comb(length, r) * 2**(2 * bits) < 100 * 2**(64 * r)
        print(f"{q:,} aligned 64-bit queries: absolute gap < 2^-{bits}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    checked = 0
    for p, m in ((47, 4), (191, 6), (383, 7), (1279, 8)):
        for width in (1, 2, 3):
            for bins in (4, 8):
                for scale, offset in ((1, 0), (3, 7), (-5, p // 3)):
                    checked += check_grid(p, m, bins, scale, offset, width)
    print(f"{checked} exact spectral bounds verified")
    target_bounds()
