"""Primitive Mersenne indicators, exact group queries and their binary readout cost."""

import resource
from itertools import accumulate
from math import exp, gcd, isqrt, prod
from time import process_time

import numpy as np
from flint import fmpz

from grid_inspector_effort import YEAR, checked_ms
from grid_inspector_mersenne_budget import candidate_probabilities
from grid_inspector_mersenne_prefix import pentagonal, theta
from grid_inspector_mersenne_primelevel import lucas_lehmer
from grid_inspector_mersenne_total import packed, sparse, unpack


def position(p):
    return ((1 << (p - 5)) - 1) // 3


def primitive_table(limit):
    """Möbius inversion with four signed residues for the reduced coordinate."""
    sections = {}
    result = bytearray(limit + 1)
    terms = 0
    for d in range(1, isqrt((96 * limit + 31) // 7) + 1, 2):
        if d % 3 == 0 or fmpz(d).moebius_mu() == 0:
            continue
        s = (3 * pow(d, -1, 16)) % 16
        s = min(s, 16 - s)
        square = d * d
        shift, remainder = divmod((4 + 3 * s * s) * square - 31, 96)
        assert remainder == 0 and shift >= 0
        if shift > limit:
            continue
        degree = (limit - shift) // square
        if s not in sections:
            bits = packed(
                degree,
                sparse(degree, pentagonal),
                sparse(degree, lambda j, residue=s: theta(j, residue)),
            )
            sections[s] = unpack(bits, degree)
        assert degree < len(sections[s])
        for j in range(degree + 1):
            result[shift + square * j] ^= sections[s][j]
        terms += 1
    print(
        "Square dilations, section sizes",
        terms,
        {s: len(v) for s, v in sections.items()},
    )
    return result, sections[3]


def check_table():
    limit = position(23)
    start = process_time()
    table, raw = primitive_table(limit)
    print("Shared table CPU ms", 1000 * (process_time() - start))
    # Check independently with integer coordinates, then with prime powers.
    direct = bytearray(limit + 1)
    maximum = 96 * limit + 31
    for b in range(1, isqrt(maximum // 3) + 1, 2):
        for a in range(1, isqrt((maximum - 3 * b * b) // 4) + 1, 2):
            index, remainder = divmod(4 * a * a + 3 * b * b - 31, 96)
            if remainder == 0 and gcd(a, b) == 1:
                direct[index] ^= 1
    assert direct == table
    powers = set()
    for base in range(3, isqrt(maximum) + 1, 2):
        if fmpz(base).is_prime():
            value = base**3
            while value <= maximum:
                powers.add(value)
                value *= base**2
    primes = 0
    for index, bit in enumerate(table):
        value = 96 * index + 31
        prime = fmpz(value).is_prime()
        assert bit == (prime or value in powers)
        primes += prime
    print(
        "Coefficients, primes, higher powers, changed",
        len(table),
        primes,
        sum(table) - primes,
        sum(x != y for x, y in zip(raw, table)),
    )

    exponents = list(range(5, 24, 2))
    hits = {p for p in exponents if fmpz(p).is_prime() and lucas_lehmer(p)}
    # Multiplication by the complementary marker and extraction of one coefficient.
    bits = int.from_bytes(np.packbits(table, bitorder="little").tobytes(), "little")
    for mask in range(1 << len(exponents)):
        selected = [p for i, p in enumerate(exponents) if mask >> i & 1]
        offsets = [limit - position(p) for p in selected]
        result = 0
        for offset in offsets:
            result ^= bits << offset
        assert ((result >> limit) & 1) == len(hits.intersection(selected)) % 2
    print("Group coefficients, LL survivors", 1 << len(exponents), sorted(hits))
    rectangle_check(table)


def rectangle_check(table):
    for p in (332_192_831, 332_237_683, 449_999_947):
        k = (p - 7) // 2
        assert 2 * k + 7 < 2**29 and 100 < k // 2 < 2**27 * 9 // 10
        assert k // 2 + 59 < k
        print("Exponent, rectangle count exceeds 2 to the power", p, k - 86)
    for k in (5, 6, 7):
        width = 1 << k
        cutoff = 1 << (k // 2)
        removed = set()
        for prime in range(5, cutoff + 1):
            if not fmpz(prime).is_prime():
                continue
            power = prime
            while power < 96 * width**2:
                if power % 96 == 31:
                    removed.add((power // 96) // width)
                power *= prime
        grid = (
            np.frombuffer(table, dtype=np.uint8, count=width**2)
            .reshape(width, width)
            .copy()
        )
        for row in removed:
            grid[row] = 0
        # Find every nonempty intersection of row supports. A largest rectangle
        # can always be enlarged to include every row containing such a set.
        rows = [
            int.from_bytes(row.tobytes(), "little") for row in np.packbits(grid, axis=1)
        ]
        supports = {(1 << width) - 1}
        for row in rows:
            supports.update({mask & row for mask in supports})
        area = max(
            mask.bit_count() * sum(row & mask == mask for row in rows)
            for mask in supports
        )
        cols = {x.tobytes() for x in np.packbits(grid.T, axis=1)}
        ones = int(grid.sum())
        assert min(len(set(rows)), len(cols)) * area >= ones
        print(
            "Width, ones, largest rectangle, distinct rows and columns",
            width,
            ones,
            area,
            len(set(rows)),
            len(cols),
        )


def locate(groups, parity):
    """Use only subset parity. Every search interval after the first hit is odd."""
    left = 0
    for right in accumulate(groups):
        if parity(left, right):
            while right - left > 1:
                middle = (left + right) // 2
                if parity(left, middle):
                    right = middle
                else:
                    left = middle
            return left
        left = right
    return None


def simulate(groups, hits):
    queries = []

    def parity(lo, hi):
        queries.append(hi - lo)
        return ((hits >> lo) & ((1 << (hi - lo)) - 1)).bit_count() & 1

    return locate(groups, parity), queries


def check_tree():
    groups = [5, 5, 4, 2, 1]
    blocks = []
    left = 0
    for size in groups:
        blocks.append(((1 << size) - 1) << left)
        left += size
    maximum = 0
    for hits in range(1 << left):
        winner, queries = simulate(groups, hits)
        if winner is None:
            assert all((hits & group).bit_count() % 2 == 0 for group in blocks)
        else:
            assert hits >> winner & 1
        assert len(queries) <= 5 and sum(queries) <= left
        maximum = max(maximum, len(queries))
    print("Exhaustive hit patterns and maximum queries", 1 << left, maximum)


def all_zero(chances):
    return exp(np.log1p(-chances).sum())


def all_even(chances):
    return (1 + all_zero(2 * chances)) / 2


def forecast():
    labels, _, chances = candidate_probabilities()
    assert 0 < chances.min() and chances.max() < 0.5
    ordered = np.sort(chances)[::-1]
    # Give the shallower tree its choice from the entire public cohort.
    half = 1 << 20
    upper = 1 - all_zero(ordered[:half]) * all_even(ordered[half : 2 * half])
    print(
        "Top 2^21 coverage, upper bound for 21 probes",
        1 - all_zero(ordered[: 2 * half]),
        upper,
    )
    assert upper < 0.5

    size = int(labels.searchsorted(450_000_000))
    labels, chances = labels[:size], chances[:size]
    groups = [639877, 639877] + [1 << k for k in reversed(range(20))]
    assert len(groups) == 22 and sum(groups) == size
    blocks = np.split(chances, list(accumulate(groups))[:-1])
    for index, group in enumerate(groups, 1):
        assert index + (group - 1).bit_length() <= 22
        assert sum(groups[:index]) + group - 1 <= size
    print("Labels and range", size, labels[0], labels[-1])
    for scale in (1.0, 0.99, 0.95):
        success = 1 - prod(all_even(scale * block) for block in blocks)
        print("Rate scale, chance", scale, success)
        if scale == 1:
            assert success > 0.5
    print("At least one hit, expected hits", 1 - all_zero(chances), chances.sum())
    # Independent parity recurrence within each block.
    failure = np.longdouble(1)
    for block in blocks:
        even = np.longdouble(1)
        for prob in block:
            even += (1 - 2 * even) * prob
        failure *= even
    assert abs((1 - failure) - (1 - prod(map(all_even, blocks)))) < 1e-12
    print("Independent parity chance", 1 - failure)
    step = checked_ms()["checked_ms"] / 1000
    for passes in (2, 3, 4):
        proof = passes * int(labels[-1]) * step
        budget = YEAR - proof - 27 * 3600
        print(
            "Passes, proof seconds, batch seconds, per query, per label",
            passes,
            proof,
            budget,
            budget / 22,
            budget / size,
        )


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (14, 15))
    start = process_time()
    check_table()
    check_tree()
    forecast()
    print(
        "Total CPU s, peak bytes",
        process_time() - start,
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    )
