"""Replay the directed square tables using actual primes and Euler powers."""

from collections import Counter, defaultdict
from csv import reader
from itertools import combinations, permutations
from math import gcd
from pathlib import Path

from flint import fmpz
from gmpy2 import jacobi


ORIGINAL = (14_933_623, 30_030)
ROWS = range(13)
PAIRS = tuple(permutations(ROWS, 2))
READS = ((0, 1), (0, 2), (0, 3), (0, 5), (0, 7), (0, 11), (2, 0), (2, 3), (1, 3))
COMPACT = ((0, 1), (0, 2), (0, 7), (0, 11), (2, 0), (2, 11), (2, 7), (1, 11), (1, 7))


def records(name, header):
    with Path(__file__).with_name(name).open(newline="") as source:
        data = reader(source)
        assert next(data) == header.split(",")
        for fields in data:
            yield tuple(map(int, fields))


def numbers(first, step):
    return tuple(first + i*step for i in ROWS)


def square_table(first, step):
    """Bit (i,j) is one for a nonsquare of P_j modulo P_i."""
    primes = numbers(first, step)
    assert first > 2 and step > 0
    assert all(fmpz(p).is_prime() for p in primes), (first, step)
    table = 0
    for k, (i, j) in enumerate(PAIRS):
        p = primes[i]
        result = pow(primes[j], (p-1)//2, p)
        assert result in (1, p-1)
        if result != 1:
            table |= 1 << k
    return table


def read_bits(table, cells):
    return sum(((table >> PAIRS.index(pair)) & 1) << k for k, pair in enumerate(cells))


def witnesses():
    tables = []
    data = records("prime_thirteen_residues.csv", "code,first,step")
    for code, first, step in data:
        assert code == len(tables)
        table = square_table(first, step)
        assert read_bits(table, READS) == code, (code, first, step)
        tables.append(table)
    assert len(tables) == len(set(tables)) == 512
    print("Distinct witness tables, directed powers", len(tables), len(tables)*len(PAIRS))
    return tables


def census(tables):
    groups = defaultdict(list)
    by_step = defaultdict(list)
    members = set()
    runs = 0
    for length, first, step, last in records("prime_thirteen.csv", "length,first,step,last"):
        assert length >= 13 and first + (length-1)*step == last <= 536_838_145
        run = range(first, last+1, step)
        assert members.isdisjoint(run)
        members.update(run)
        runs += 1
        for offset in range(length-12):
            line = first + offset*step, step
            table = square_table(*line)
            code = read_bits(table, READS)
            assert tables[code] == table, line
            groups[code].append(line)
            by_step[step % 8].append(code)
    counts = Counter(map(len, groups.values()))
    windows = sum(map(len, groups.values()))
    assert (runs, len(members), windows, len(groups)) == (494, 6524, 596, 345)
    assert counts == {1: 181, 2: 99, 3: 50, 4: 10, 5: 4, 7: 1}
    sizes = {r: (len(codes), len(set(codes))) for r, codes in sorted(by_step.items())}
    assert sizes == {0: (164, 80), 2: (154, 91), 4: (128, 77), 6: (150, 97)}
    print("Grid windows, directed powers, distinct tables", windows, windows*len(PAIRS), len(groups))
    print("Multiplicity counts", sorted(counts.items()))
    print("Step mod 8, windows and distinct tables", sizes)
    return groups


def distances(tables, groups):
    histogram = Counter()
    gap11 = sum(1 << k for k, (i, j) in enumerate(PAIRS) if abs(j-i) == 11)
    for a, b in combinations(range(len(tables)), 2):
        delta = tables[a] ^ tables[b]
        distance = delta.bit_count()
        histogram[distance] += 1
        if distance == 4:
            assert delta == gap11 and a ^ b == 1 << 5
    assert histogram.total() == 130_816
    assert sorted(histogram.items())[:3] == [(4, 256), (12, 256), (16, 256)]
    code, = [key for key, lines in groups.items() if ORIGINAL in lines]
    assert groups[code] == [ORIGINAL]
    nearest = sorted(groups[code ^ (1 << 5)])
    assert nearest == [(6_847_783, 22_372_350), (101_720_863, 18_288_270),
                       (277_912_543, 14_804_790)]
    print("Pair distances, first three frequencies", sorted(histogram.items())[:3])
    print("Original code, nearest grid lines", code, nearest)


def retained_primes(tables):
    """Retain all directed cells within a given set of row indices."""
    assert len({read_bits(table, COMPACT) for table in tables}) == 512
    complete = {4: 0, 5: 88, 11: 74, 12: 13}
    for size, expected in complete.items():
        counts = Counter()
        for rows in combinations(ROWS, size):
            mask = sum(1 << k for k, (i, j) in enumerate(PAIRS) if i in rows and j in rows)
            count = len({table & mask for table in tables})
            counts[count] += 1
        print("Retained primes, distinct table counts and frequencies", size, sorted(counts.items()))
        assert counts[512] == expected
        if size == 4:
            assert max(counts) == 256


def composite_controls():
    primes = numbers(*ORIGINAL)
    # CRT modulo 13*p: a multiple of 13 is always a square modulo 13.
    # Compare its square status at the other prime factor directly.
    assert all(p % 13 == 3 for p in primes)
    for i, j in PAIRS:
        p, q = primes[i], primes[j]
        assert pow(13*q, (p-1)//2, p) == pow(q, (p-1)//2, p)

    # A different control keeps the actual step and pairwise coprimality.
    # Here the test concerns Jacobi signs alone.
    composites = numbers(20_699_383, ORIGINAL[1])
    factors = (41, 53, 1187, 659, 89, 3221, 83, 31, 101, 17, 29, 19, 23)
    for n, d in zip(composites, factors, strict=True):
        assert 1 < d < n and n % d == 0
    for i, j in PAIRS:
        assert gcd(composites[i], composites[j]) == 1
        assert jacobi(composites[j], composites[i]) == jacobi(primes[j], primes[i])
    print("Composite controls matched all", len(PAIRS), "cells each")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    tables = witnesses()
    groups = census(tables)
    distances(tables, groups)
    retained_primes(tables)
    composite_controls()
