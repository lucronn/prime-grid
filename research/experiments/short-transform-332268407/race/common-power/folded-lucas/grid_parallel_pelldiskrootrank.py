"""Check the first two high bits of a common 2-adic disk root."""

from math import gcd
from time import process_time

import numpy as np
from flint import ctx

from grid_parallel_pelldisk import RADIUS_BITS, SHIFT, M

CUT = 16


def root(y, precision):
    """The 1 mod 4 branch, returned modulo 2^precision by a one-bit lift."""
    target = 1 - 8 * y * y
    x = 1
    for bit in range(2, precision):
        if (target - x * x) >> (bit + 1) & 1:
            x += 1 << bit
    assert x % 4 == 1 and (x * x - target) % (2 << precision) == 0
    return x


def slope(y, bits):
    return -y * pow(root(y, bits), -1, 1 << bits) % (1 << bits)


def signs(s):
    """Exercise every root bit comparison in a reduced low/high table."""
    b = s + 2
    r = b + s + 1
    size = 1 << s
    repetitions = 1 << (b - s)
    columns = size // 4
    mask = np.arange(columns)
    matrix = []
    assert sorted(slope(y, s) for y in range(1, size, 2)) == list(range(1, size, 2))
    for y in range(1, 1 << b, 2):
        offset = root(y, r + 2) >> (b + 3)
        z = (offset + slope(y, s) * mask) % size
        expected = np.where((z < size // 4) | (z >= 3 * size // 4), 1, -1)
        line = []
        for j in range(columns):
            actual = root(y + (j << b), r + 2)
            assert (actual >> (b + 3)) == z[j]
            line.append(1 if actual >> r in (0, 3) else -1)
        assert np.array_equal(line, expected)
        matrix.append(line)
    # Orthogonal DFT columns followed by a row/column absolute-sum bound.
    wave = np.ones(size)
    wave[size // 4 : 3 * size // 4] = -1
    absolute = np.abs(np.fft.fft(wave)) / size
    assert max(absolute[::2]) < 1e-12
    total = float(absolute.sum())
    values = np.linalg.svd(np.array(matrix, dtype=float), compute_uv=False) ** 2
    assert values[0] <= size * repetitions * total**2 + 1e-6
    needed = int(np.searchsorted(np.cumsum(values), 0.75 * values.sum())) + 1
    assert needed + 1e-7 >= 3 * columns / (8 * total**2)
    print("Signs: s, shape, rank at half sign RMS", s, len(matrix), columns, needed)
    return len(matrix) * columns


def check_differences(s):
    b = 2 * s + 3
    r = b + s + 1
    size = 1 << s
    count = 1 << (b - s)
    modulus = 1 << (r + 2)
    values = [root(1 + i * size, r + 2) for i in range(2 * count)]
    for t in range(1, count):
        factor = t & -t
        spacing = factor << (2 * s + 3)
        shift = (values[t] - values[0]) % spacing
        bins = [0] * (count // factor)
        for i in range(count):
            diff = (values[t + i] - values[i]) % modulus
            quotient, remainder = divmod(diff, spacing)
            assert remainder == shift
            bins[quotient] += 1
        assert set(bins) == {factor}
    return count * (count - 1)


def check_minor(s, period, cut):
    """Construct the signed-difference minor over the integers before reduction."""
    b = 2 * s + 3
    r = b + s + 1
    size = 1 << s
    count = 1 << (b - s)
    step = period * (1 << (cut - 1)) + 1
    high = range(0, 1 << (s - cut), period)
    last = (size // 2 - 1) // step
    assert high[last] == period * last and last >= 1
    a = next(a for a in range(1, size, 2) if slope(a, s) * period % size == step)
    phases = {}
    collisions = 0
    population = 0
    for i in range(count):
        y = a + i * size
        if gcd(y, period) > 1:
            continue
        c = root(y, r + 2) >> (b + 3)
        if c not in phases:
            phases[c] = [0, y]
        previous = phases[c][0]
        phases[c][0] += 1
        collisions += 2 * previous + 1
        population += 1
    assert collisions * size <= 4 * count * (count - 1) + size * count * (1 + b - s)
    assert population**2 <= collisions * len(phases)

    # Changes at the two quarter points, one per half period.
    pivot = {}
    for c, (_, y) in phases.items():
        threshold = (size // 4 - c) % (size // 2)
        index = (threshold + step - 1) // step
        if 1 <= index <= last:
            pivot[index] = y
    assert 2 * step * (len(pivot) + 1) >= len(phases)
    for col, y in pivot.items():
        before = root(y + ((period * (col - 1)) << b), r + 2) >> r
        after = root(y + ((period * col) << b), r + 2) >> r
        assert (before in (0, 3)) != (after in (0, 3))
    print(
        "Minor: s, period, distinct phases, pivots", s, period, len(phases), len(pivot)
    )
    return len(pivot)


def prize():
    r = RADIUS_BITS
    assert r == 166_096_419 and 2 * r == M + 30 and SHIFT >= r + 3
    assert 2 * (r - 1 - CUT) + 3 == M - 1
    s = 55_365_462
    b = r - s - 1
    w = b - s
    assert w == s + 32 and 4 * (w + 1) < 1 << 32
    # Four times the collision constant is below 17.
    for period, denominator, loss in ((1, 5, 19), (15, 17, 24)):
        step = period * (1 << (CUT - 1)) + 1
        assert 2 * step * denominator + 1 < 1 << loss
        assert loss * 2 < s
        print("All-field rank > 2^", s - loss, "period", period)
    s = 83_048_208
    b = r - s - 1
    assert b >= s + 1 and 2 * b >= r
    # log(2)<7/10 by the first four terms of exp(7/10).
    assert 6000 + 4200 + 1470 + 343 > 12000
    assert 20 + 14 * s < 10 * (1 << 27)
    for loss, blocks in ((72, 1), (80, 256)):
        assert 3 * (1 << (loss - CUT - 54)) > 8 * blocks
        print("Real rank at RMS 1/4 > 2^", s - loss, "blocks", blocks)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    prize()
    print("Root-bit comparisons", sum(signs(s) for s in range(4, 9)))
    print("Fixed-step differences", sum(check_differences(s) for s in range(3, 7)))
    print(
        "Checked pivots", sum(check_minor(s, p, 2) for s in (7, 9, 11) for p in (1, 15))
    )
    print("CPU seconds", process_time() - start)
