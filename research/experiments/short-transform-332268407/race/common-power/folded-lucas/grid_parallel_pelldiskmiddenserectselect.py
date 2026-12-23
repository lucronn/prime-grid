"""Arbitrary threshold combinations on Proth multipliers, with exact sieve bounds."""

from math import prod, sqrt
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

WIDTH_FLOOR = 132_000_000
SIEVE_PRIMES = (17, 19, 23, 29, 31, 37, 41, 43)
CASES = (
    # maximum group width, gates, rarity bits, skipped prime bits
    (1, 64, 1024, 5000),
    (1, 1024, 1024, 52500),
    (8, 16, 512, 2048),
    (16, 8, 256, 1344),
)


def budget(width, gates, rarity, skip):
    log2 = arb(2).log()
    pi = arb.pi()
    assert 166096402 - 2 * 2**24 > WIDTH_FLOOR
    assert 332192807 * log2 + arb(6).log() > 100_000_000 * arb(10).log()
    assert 332192808 * log2 + arb(12).log() < 100_000_001 * arb(10).log()
    assert (5 * pi / 32).cos() ** 6 < arb(1) / 2
    assert ((pi / 8).cos() * (3 * pi / 16).cos()) ** 3 < arb(1) / 2
    assert 3**81 < 2**130

    # Cramer bound on the Fourier 1-norm of a single threshold gate.
    dimension = 2 ** (29 + width)
    height = arb(3).log() + (dimension + 1) * arb(dimension).log()
    assert 2 + height < 2 ** (35 + width)
    cost = (36 + width) * gates + rarity
    level = 2_750_000 // width
    split = 600_000 // width
    assert skip < split < 2 * level

    def rate(r):
        blocks = WIDTH_FLOOR // (2 * r)
        y = (-blocks * log2 / (6 * width)).exp()
        return 2 * (1 + y).log() / log2

    penalty = arb(3) / 4
    assert rate(2 * level) < penalty
    small = cost + 132 - skip * (penalty - rate(split))
    large = cost + 132 - split * (penalty - rate(2 * level))
    overhead = (2 * level * (1 + level * log2) ** 3).log() / log2
    assert small + overhead < -100 and large + overhead < -100
    lx = skip * log2
    mertens = arb.const_euler().exp() * (lx + arb("0.2") / lx)
    upper = mertens / (level * log2) + arb(2) ** -100
    print(
        width,
        gates,
        cost,
        level,
        (small + overhead).str(8),
        (large + overhead).str(8),
        upper.str(11),
        (1 - (1 - upper) ** 14).str(11),
    )


def threshold_outputs(x, shift, wheel, width):
    """Two comparisons per prime identify a zero among centered block residues."""
    size = len(x)
    code = np.zeros(size, dtype=np.uint16)
    eligible = np.ones(size, dtype=bool)
    screened = np.ones(size, dtype=bool)
    for index, p in enumerate(SIEVE_PRIMES):
        multiplier = pow(2, shift, p) * wheel % p
        constant = (1 + multiplier * (6 * size + wheel % 6)) % p
        slope = 6 * multiplier % p
        score = np.zeros(size, dtype=np.int64)
        for bit in range(0, size.bit_length() - 1, width):
            mask = ((1 << width) - 1) << bit
            contribution = slope * (x & mask) + (constant if bit == 0 else 0)
            score += (contribution + p // 2) % p - p // 2
        direct = (constant + slope * x) % p
        assert np.all(score % p == direct)
        if width == 8:
            assert np.array_equal(score == 0, direct == 0)
        eligible &= score != 0
        screened &= direct != 0
        code |= (score > 0).astype(np.uint16) << index
    return code, eligible, screened


def prime_flags(size, shift, wheel):
    flags = np.zeros(size, dtype=bool)
    for x in range(size):
        k = wheel * (6 * (size + x) + wheel % 6)
        n = 1 + (k << shift)
        assert k < 2**shift and n % 12 == 5
        flags[x] = fmpz(n).is_prime()
        if flags[x]:
            assert pow(3, (n - 1) // 2, n) == n - 1
    return flags


def choose_cells(code, eligible, primes):
    """Take whole sign patterns in decreasing order of their exact prime fraction."""
    counts = np.bincount(code[eligible], minlength=256)
    hits = np.bincount(code[primes], minlength=256)
    order = np.argsort(-hits / np.maximum(counts, 1), kind="stable")
    end = np.searchsorted(2 * counts[order].cumsum(), counts.sum()) + 1
    selected = np.zeros(256, dtype=bool)
    selected[order[:end]] = True
    return selected


def controls():
    size = 2**14
    x = np.arange(size, dtype=np.int64)
    wheel = prod((5, 7, 11, 13))
    widths = (1, 8)
    totals = np.zeros((2, 2, 5), dtype=np.int64)
    expected = np.zeros((2, 2))
    variance = np.zeros((2, 2))
    for base in range(30, 62, 4):
        tables = {}
        for test, shift in enumerate((base, base + 2)):
            flags = prime_flags(size, shift, wheel)
            for i, width in enumerate(widths):
                code, eligible, screened = threshold_outputs(x, shift, wheel, width)
                assert np.all(eligible[screened]) and np.all(screened[flags])
                if not test:
                    tables[width] = choose_cells(code, eligible, flags)
                chosen = eligible & tables[width][code]
                live = eligible.sum()
                count = chosen.sum()
                rate = flags.sum() / live
                totals[i, test] += (
                    screened.sum(),
                    live,
                    flags.sum(),
                    count,
                    flags[chosen].sum(),
                )
                expected[i, test] += rate * count
                variance[i, test] += (
                    count * rate * (1 - rate) * (live - count) / (live - 1)
                )
    print(
        "Width, holdout, screened, eligible, primes, selected, selected primes, expected, SD"
    )
    for i, width in enumerate(widths):
        for test in (0, 1):
            print(
                width,
                test,
                totals[i, test].tolist(),
                round(expected[i, test], 4),
                round(sqrt(variance[i, test]), 4),
            )


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    print("Width, gates, cost, level, log2 errors, per draw and 14 draws")
    for settings in CASES:
        budget(*settings)
    controls()
    print("CPU seconds", round(process_time() - start, 3))
