"""Shared subset-size filter, smallest universal period and balanced cuts."""

import resource
from collections import Counter
from itertools import combinations
from math import isqrt
from random import Random
from time import process_time

from flint import fmpz

from grid_inspector_mersenne_foldsum import ll
from grid_knownresidual import exponents


def cyclic_rows(m, period=None):
    """Each lane stores sum parities, one bit per residue at the chosen period."""
    if period is None:
        period = m
    mask = (1 << period) - 1
    row = [1] + [0] * 11
    for position in range(m):
        j = position % period
        row = [
            current ^ (((previous << j) & mask) | (previous >> (period - j)))
            for current, previous in zip(row, row[-1:] + row[:-1])
        ]
    return row


def exact_prefixes(labels):
    """Keep ordinary sums and perform no cyclic reduction until each readout."""
    row = [1] + [0] * 11
    for j in range(max(labels)):
        row = [
            current ^ (previous << j)
            for current, previous in zip(row, row[-1:] + row[:-1])
        ]
        if j + 1 in labels:
            m = j + 1
            folded = []
            for bits in row:
                value = 0
                while bits:
                    value ^= bits & ((1 << m) - 1)
                    bits >>= m
                folded.append(value)
            assert folded == labels[m]


def split_row(positions):
    """Enumerate subsets in each half without using cyclic polynomial products."""

    def half_counts(values):
        counts = [Counter() for _ in range(12)]
        for size in range(len(values) + 1):
            counts[size % 12].update(
                sum(subset) for subset in combinations(values, size)
            )
        return [[k for k, count in group.items() if count % 2] for group in counts]

    split = len(positions) // 2
    left = half_counts(positions[:split])
    right = half_counts(positions[split:])
    modulus = max(positions) + 1
    result = 0
    for size, group in enumerate(left):
        for i in group:
            for j in right[(2 - size) % 12]:
                result ^= 1 << ((i + j) % modulus)
    return result


def square_row(m):
    """Construct the row from the two half-square sums in the field proof."""
    result = bytearray((m + 7) // 8)
    result[0] = 1
    for i in range(1, m // 2 + 1):
        square = i * i % m
        for index in (square, -square % m):
            result[index // 8] ^= 1 << (index % 8)
    return int.from_bytes(result, "little")


def subset_checks():
    rows = {}
    for p in range(3, 16, 2):
        m = 2**p - 1
        start = process_time()
        row = cyclic_rows(m)
        midpoint = process_time()
        assert row[2] == square_row(m)
        end = process_time()
        prime = bool(fmpz(m).is_prime())
        assert ll(p) == prime
        assert row[2] == row[6] ^ row[10]
        assert ((row[2] >> 1) & 1) == prime
        assert (row[2] == (1 << m) - 1) == prime
        rows[m] = row
        print(
            "p, prime, support, subset and square ms",
            p,
            prime,
            row[2].bit_count(),
            round(1000 * (midpoint - start), 3),
            round(1000 * (end - midpoint), 3),
        )
    exact_prefixes({m: row for m, row in rows.items() if m <= 2047})
    for m, n in ((7, 7), (7, 31), (31, 31)):
        assert split_row(list(range(m)) + [0] * (n - m)) == rows[m][2]
    batches = 0
    for size in range(1, len(rows) + 1):
        for batch in combinations(rows, size):
            parity = 0
            for m in batch:
                row = rows[m]
                # Add all later positions as vertices of weight zero.
                if m < max(batch):
                    row = [row[i - 4] ^ row[i - 8] for i in range(12)]
                parity ^= (row[2] >> 1) & 1
            assert parity == sum(int(fmpz(m).is_prime()) for m in batch) % 2
            batches += 1
    print("Batches, shared prefix lanes", batches, 12 * sum(m <= 2047 for m in rows))


def scaling():
    for p in (13, 17, 19, 21, 23):
        m = 2**p - 1
        start = process_time()
        row = square_row(m)
        elapsed = process_time() - start
        bit = (row >> 1) & 1
        assert bit == fmpz(m).is_prime()
        repeats = 10_000
        start = process_time()
        assert sum(ll(p) for _ in range(repeats)) == repeats * bit
        average = (process_time() - start) / repeats
        print(
            "p, support, square and Lucas decision us",
            p,
            row.bit_count(),
            round(elapsed * 1e6, 3),
            round(average * 1e6, 3),
        )


def short_periods():
    checks = 0
    for p in range(3, 14, 2):
        half = 1 << (p - 1)
        predicted = [0] * 12
        for k in range(2 * half):
            predicted[k % 12] ^= 1 << (-k % half)
        assert cyclic_rows(2 * half - 1, half) == predicted
        for later in range(p + 2, 14, 2):
            for g in range(1, p - 1):
                if (later - p) % g:
                    continue
                period = ((1 << g) - 1) << (p - g - 1)
                assert cyclic_rows(2**p - 1, period) == cyclic_rows(
                    2**later - 1, period
                )
                checks += 1

    # Same positive and negative controls as the archived sphere comparison.
    prime, composite, witness = 77_232_917, 407_534_357, 64_390_428_407
    assert prime in exponents() and fmpz(composite).is_prime()
    assert 1 < witness < 2**40 and pow(2, composite, witness) == 1
    gap = composite - prime
    divisors = {
        d
        for i in range(1, isqrt(gap) + 1)
        if gap % i == 0
        for d in (i, gap // i)
        if d <= prime - 2
    }
    assert all((gap % d) == 0 and prime - d - 1 >= 1 for d in divisors)
    print(
        "Mixed period checks and control periods",
        checks,
        len(divisors),
        max(divisors),
        prime - 1 - max(divisors),
    )


def cardinalities(n, d, period):
    """(1+y^d)^(n/d) by Frobenius, wrapping at the requested period."""
    assert n % d == 0
    result = 1
    copies = n // d
    mask = (1 << period) - 1
    step = d % period
    while copies:
        if copies & 1:
            result ^= ((result << step) | (result >> (period - step))) & mask
        copies >>= 1
        step = (2 * step) % period
    return result


def period_check():
    cases = [
        (3, 7),
        (5, 31),
        (7, 127),
        (11, 2047),
        (11, 23),
        (11, 89),
        (13, 8191),
        (17, 131071),
        (19, 524287),
        (23, 8388607),
        (23, 47),
        (23, 178481),
    ]
    for period in range(1, 13):
        equations = []
        for p, d in cases:
            m = 2**p - 1
            # A p-dependent constant disappears on subtracting the d=1 row.
            difference = cardinalities(m, d, period) ^ cardinalities(m, 1, period)
            equations.append((difference, int(d % 4 == 3)))
        matches = [
            mask
            for mask in range(1 << period)
            if all((mask & row).bit_count() % 2 == target for row, target in equations)
        ]
        if period == 12:
            assert 1 << 2 in matches
        else:
            assert not matches
    print("Periods excluded, period 12 masks", 11, len(matches))
    for d, m in ((1, 7), (5, 11), (7, 1), (7, 13), (11, 5)):
        row = cardinalities(d * m, d, 12)
        assert ((row >> 2) & 1) == (d % 4 == 1)
        assert ((row >> 2) & 1) == (((row >> 6) ^ (row >> 10)) & 1)


def reachable(vertices, n):
    """Verify each possible total directly, using bit sets for distinct subsets."""
    mask = (1 << n) - 1
    rows = [1] + [0] * 23
    for j in vertices:
        for i in range(23, 0, -1):
            old = rows[i - 1]
            rows[i] |= ((old << j) & mask) | (old >> (n - j))
    return rows


def balanced_cuts():
    n = 2047
    prefix = 511
    rng = Random(31)
    orders = [list(range(n)), sorted(range(n), key=lambda j: j % 3)]
    for _ in range(6):
        order = list(range(n))
        rng.shuffle(order)
        orders.append(order)
    for order in orders:
        for half in (order[: n // 2], order[n // 2 :]):
            rows = reachable([j for j in half if j >= prefix], n)
            assert all(row == (1 << n) - 1 for row in rows[12:])
    # The elementary pair count exceeds 21% of the modulus from n=2047.
    size = (n + 1) // 4 - 11
    assert 100 * (size * (size - 1) - 20 * n) > 21 * n * (size - 20)
    assert 6 * 21 * 23 - 5 * 100 > 100 * 23
    print(
        "Cuts, realizable cardinality and residue pairs per side", len(orders), 12 * n
    )


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (7, 8))
    start = process_time()
    subset_checks()
    scaling()
    short_periods()
    period_check()
    balanced_cuts()
    print("CPU seconds", process_time() - start)
