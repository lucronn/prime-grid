"""Check and merge the two further screens on the full prime rectangle."""

from math import prod
from time import process_time

import numpy as np
from flint import ctx, fmpz
from gmpy2 import gcd, mpz

from grid_parallel_pelldiskmiddenserectangle import (
    CUTOFF,
    SIDE,
    A,
    B,
    algebraic,
    prime_range,
)
from grid_parallel_pelldiskmiddenserectclass import build, combine, digest, strike
from grid_parallel_pelldiskmiddenserectrate import DEEP


def powers(base, modulus):
    """Use 64 blocks of 128 powers. Products fit in a signed 64-bit word."""
    width = 128
    stride = pow(base, width, modulus)
    long_steps = np.empty(SIDE // width, dtype=np.int64)
    short_steps = np.empty(width, dtype=np.int64)
    for vector, step in ((long_steps, stride), (short_steps, base)):
        value = 1
        for k in range(len(vector)):
            vector[k] = value
            value = (value * step) % modulus
    return (np.outer(long_steps, short_steps) % modulus).ravel()


def clear(grid, p, transpose):
    """Match powers along one dimension, then repeat by that power's period."""
    if transpose:
        first, second = 81, pow(16, -1, p)
        grid = grid.T
    else:
        first, second = pow(16, -1, p), 81
    residues = powers(first, p)
    repeats = np.flatnonzero(residues == 1)
    period = int(repeats[1]) if len(repeats) > 1 else SIDE
    position = np.full(p, -1, dtype=np.int16)
    position[residues[:period]] = np.arange(period)
    sign = -1 if transpose else 1
    target = -pow(2, sign * A, p) * pow(3, sign * B, p) % p
    offsets = position[(target * powers(second, p)) % p]
    rows = np.flatnonzero(offsets >= 0)
    if not len(rows):
        return
    cols = offsets[rows]
    copies, tail = divmod(SIDE, period)
    end = SIDE - tail
    grid[:, :end].reshape(SIDE, copies, period)[rows, :, cols] = False
    if tail:
        inside = cols < tail
        grid[rows[inside], end + cols[inside]] = False


def pack(grid):
    return [
        int.from_bytes(r, "little")
        for r in np.packbits(grid, axis=1, bitorder="little")
    ]


def trial(transpose):
    start = process_time()
    grid = np.ones((SIDE, SIDE), dtype=bool)
    for p in prime_range(5, CUTOFF):
        if p % 3 == 1:
            clear(grid, p, transpose)
    base = pack(grid)
    assert sum(r.bit_count() for r in base) == 12_222_992
    algebraic(base, reverse=transpose)
    assert (
        digest(base)
        == "a49a5cec3dfa6e32cba5dc28a1eef90765d3fb065fedf00a070aa43a0eb55ca9"
    )
    for p in prime_range(CUTOFF + 1, DEEP):
        if p % 3 == 1:
            clear(grid, p, transpose)
    live = [r & b for r, b in zip(pack(grid), base)]
    print("Trial transposed, CPU", transpose, process_time() - start)
    return base, live


def counts(rows):
    split = [0, 0]
    for j, row in enumerate(rows):
        split[int((B + 4 * j) % 3 == 0)] += row.bit_count()
    print("Branches, count, digest", split, sum(split), digest(rows))
    return sum(split)


def diagonal(deep, p, period, start, slope, first_row, spacing):
    """Certify the initial cell and both translations of a whole band."""
    assert (pow(2, A + 4 * start, p) * pow(3, B + 4 * first_row, p) + 1) % p == 0
    assert pow(16, period, p) == pow(81, spacing, p) * pow(16, slope, p) % p == 1
    mask = sum(1 << i for i in range(0, SIDE, period))
    hits = [0] * SIDE
    for k, j in enumerate(range(first_row, SIDE, spacing)):
        hits[j] = deep[j] & (mask << ((start + slope * k) % period))
    return hits


def independent_periods(base, deep, lines):
    """Verify the period pass using just its divisors and direct power tables."""
    divisors = {p for p, *_ in lines}
    assert len(divisors) == 422 and sum(p > DEEP for p in divisors) == 63
    assert max(divisors) == 11_874_241 and all(fmpz(p).is_prime() for p in divisors)
    grid = np.ones((SIDE, SIDE), dtype=bool)
    bands = [
        (264_331, 801, 553, 684, 0, 1),
        (139_969, 1458, 979, 834, 0, 1),
        (145_501, 485, 356, 146, 0, 1),
        (140_617, 279, 169, 192, 2, 7),
        (1_422_061, 685, 481, 631, 0, 1),
    ]
    remaining = deep.copy()
    for p, *parameters in bands:
        hits = diagonal(deep, p, *parameters)
        grid.fill(True)
        clear(grid, p, False)
        assert [r & ~keep for r, keep in zip(deep, pack(grid))] == hits
        extra = sum((r & h).bit_count() for r, h in zip(remaining, hits))
        print("Band, hits, new", p, sum(h.bit_count() for h in hits), extra)
        remaining = [r & ~h for r, h in zip(remaining, hits)]
    grid.fill(True)
    for p in sorted(divisors):
        clear(grid, p, False)
    return [r & keep for r, keep in zip(base, pack(grid))]


def all_short_periods():
    """Cover every joint order up to twice the maximum coordinate difference."""
    start = process_time()
    limit = 2 * (SIDE - 1)
    largest = 0
    for r in range(2, SIDE):
        s = limit // r + 1
        columns = (SIDE + r - 1) // r
        rows = (SIDE + s - 1) // s
        largest = max(largest, columns * rows)
    assert largest == SIDE - SIDE // 3 == 5462
    small = prod(map(mpz, prime_range(2, DEEP)))
    seen = mpz(1)
    lines = []
    for m in range(limit, limit // 2, -1):
        period = 4 * m
        h = gcd((mpz(1) << period) - 1, mpz(3) ** period - 1)
        for old in (small, seen):
            while (common := gcd(h, old)) > 1:
                h //= common
        if h == 1:
            continue
        seen *= h
        powers = {int(p): int(p) ** e for p, e in fmpz(period).factor()}
        lines.extend(combine(int(h), powers))
    divisors = {p for p, *_ in lines}
    assert seen.bit_length() == 19_358
    assert len(divisors) == len(lines) == 302
    assert max(divisors) == 32_397_061 and all(fmpz(p).is_prime() for p in divisors)
    print(
        "Joint order cutoff, divisors, CPU", limit, len(lines), process_time() - start
    )
    return lines


def optimal_bands(deep, lines):
    """Check the top five and bound every alternative by individual counts."""
    ranked = sorted(
        ((strike(deep.copy(), [line])[0], line) for line in lines), reverse=True
    )
    assert sum(hits > 0 for hits, _ in ranked) == 214
    assert ranked[5][0] == 4557
    assert [line[0] for _, line in ranked[:5]] == [
        264_331,
        139_969,
        145_501,
        140_617,
        1_422_061,
    ]
    remaining = deep.copy()
    union = individual = 0
    for index, (hits, line) in enumerate(ranked[:5]):
        added, _ = strike(remaining, [line])
        union += added
        competitor = individual + max(5462, ranked[index + 1][0])
        assert union > competitor
        print(
            "Prime, hits, extra, union, alternative bound",
            line[0],
            hits,
            added,
            union,
            competitor,
        )
        individual += hits
    assert union == 52_580


def extend(merged, previous):
    """Check the new rules against ordinary residue matching at every cell."""
    lines = all_short_periods()
    old = {p for p, *_ in previous}
    extra = [line for line in lines if line[0] not in old]
    assert len(extra) == 270
    grid = np.ones((SIDE, SIDE), dtype=bool)
    for p, *_ in extra:
        clear(grid, p, True)
    result = [r & keep for r, keep in zip(merged, pack(grid))]
    replay = merged.copy()
    removed, _ = strike(replay, extra)
    assert replay == result and removed == 204_112
    assert (
        digest(result)
        == "9f4c1e6debb1f74068754bfd21e3d6c72ae7e49a4af75e1bb48dfacf13cb7263"
    )
    return result, lines


def main():
    ctx.threads = 1
    base, deep = trial(False)
    assert (base, deep) == trial(True)
    total = counts(base)
    trial_count = counts(deep)
    assert (
        digest(deep)
        == "53b23d641d4ab2915febbfd750085d283a850caa1ebe7a491da71ed051d2e0ac"
    )
    lines, _ = build()
    periods = independent_periods(base, deep, lines)
    assert (
        digest(periods)
        == "0f30250ab9b4844b6008b5aafd321afdbe2d8055382d8c44fc018f6538fbfe95"
    )
    removed = total - counts(periods)
    merged = [x & y for x, y in zip(periods, deep)]
    replay = deep.copy()
    unique, details = strike(replay, lines)
    assert replay == merged
    intermediate = counts(merged)
    assert (
        digest(merged)
        == "325d0be6884848547291fb08d4048f3b4f970dd7fdb7fa567e17d937b3435170"
    )
    assert unique == trial_count - intermediate == 80_286
    assert (total, trial_count, removed, intermediate) == (
        11_799_688,
        9_165_959,
        1_055_859,
        9_085_673,
    )
    print(
        "New trial, period, shared, unique period",
        total - trial_count,
        removed,
        removed - unique,
        unique,
    )
    assert len(details) == 28
    result, short_lines = extend(merged, lines)
    final = counts(result)
    assert final == 8_881_561
    optimal_bands(deep, short_lines)
    print(
        "Excluded since original, cumulative, reduction, ratio",
        total - final,
        SIDE**2 - final,
        1 - final / total,
        total / final,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    main()
