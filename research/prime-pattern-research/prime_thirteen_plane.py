"""Construct a prime magic square from thirteen locally balanced four-point blocks."""

from bisect import bisect_right
from collections import defaultdict
from csv import writer
from itertools import combinations, product
from pathlib import Path

from flint import fmpz

from prime_thirteen_directions import FIRST, ROWS, STEP


LINE = tuple(FIRST+k*STEP for k in ROWS)
EDGES = tuple(combinations(ROWS, 2))
CYCLIC = {tuple(sorted((k+i) % 13 for i in (0, 1, 3, 9))) for k in ROWS}


def midpoint(i, j):
    return (7*(i+j)) % 13


def pairs():
    """Prime pairs may only be separated from their center by a multiple of six."""
    return [tuple(h for h in range(6, STEP//2, 6)
                  if fmpz(p-h).is_prime() and fmpz(p+h).is_prime()) for p in LINE]


def choices(block, allowed):
    """Orient the first edge positively. The three edges at the last vertex are forced."""
    keys = tuple(midpoint(i, j) for i, j in combinations(block, 2))
    ab, ac, ad, bc, bd, cd = (allowed[k] for k in keys)
    for x in sorted(ab):
        if x <= 0:
            continue
        ys = [y for y in ac if -x-y in ad]
        if not ys:
            continue
        zs = [z for z in bc if x-z in bd]
        for y, z in product(ys, zs):
            if y+z not in cd:
                continue
            values = x, y, -x-y, z, x-z, y+z
            marks = tuple(zip(keys, map(abs, values), strict=True))
            if len(set(marks)) == 6:
                yield max(map(abs, values)), block, values, marks


def catalog(distances, limit, blocks):
    allowed = [set(ds[:bisect_right(ds, limit)]) for ds in distances]
    for offsets in allowed:
        offsets.update([-d for d in offsets])
    return sorted(row for block in blocks for row in choices(block, allowed))


def tile(rows, limit):
    """Cover all 78 edges once and use each (center, distance) at most once."""
    by_edge = dict.fromkeys(EDGES, 0)
    by_vertex = dict.fromkeys(ROWS, 0)
    by_mark = defaultdict(int)
    count = 0
    for radius, block, _, marks in rows:
        if radius > limit:
            break
        bit = 1 << count
        count += 1
        for vertex in block:
            by_vertex[vertex] |= bit
        for edge in combinations(block, 2):
            by_edge[edge] |= bit
        for mark in marks:
            by_mark[mark] |= bit
    constrained = sorted(by_edge, key=lambda e: by_edge[e].bit_count())
    visits = 0

    def place(remaining, available):
        nonlocal visits
        visits += 1
        if not remaining:
            return ()
        candidates = available
        n = available.bit_count()
        for edge in remaining:
            options = available & by_edge[edge]
            if not options:
                return None
            if options.bit_count() < n:
                candidates = options
                n = candidates.bit_count()
        while candidates:
            bit = candidates & -candidates
            candidates ^= bit
            index = bit.bit_length()-1
            _, block, _, marks = rows[index]
            used = set(combinations(block, 2))
            # The four vertices each meet three other blocks, accounting
            # for all twelve others. A disjoint block cannot participate.
            adjoining = 0
            for vertex in block:
                adjoining |= by_vertex[vertex]
            rest = available & adjoining
            for edge in used:
                rest &= ~by_edge[edge]
            for mark in marks:
                rest &= ~by_mark[mark]
            completion = place([edge for edge in remaining if edge not in used], rest)
            if completion is not None:
                return (index,)+completion
        return None

    cover = place(constrained, (1 << count)-1)
    print("Radius, options, nodes, feasible", limit, count, visits, cover is not None)
    return None if cover is None else [rows[i] for i in cover]


def minimize(distances, blocks, bound):
    rows = catalog(distances, bound, blocks)
    print("Labelled choices, distinct blocks", len(rows), len({row[1] for row in rows}))
    high = tile(rows, bound)
    if high is None:
        return None
    lo = max(ds[5] for ds in distances)//6-1
    hi = max(row[0] for row in high)//6
    while hi-lo > 1:
        mid = (lo+hi)//2
        trial = tile(rows, 6*mid)
        if trial is None:
            lo = mid
        else:
            high = trial
            hi = max(row[0] for row in high)//6
    assert tile(rows, 6*lo) is None
    return high


def build(cover):
    square = [[LINE[midpoint(i, j)] for j in ROWS] for i in ROWS]
    edges = set()
    for radius, block, values, _ in cover:
        print("Block, signed offsets, radius", block, values, radius)
        balance = dict.fromkeys(block, 0)
        for (i, j), h in zip(combinations(block, 2), values, strict=True):
            assert (i, j) not in edges
            edges.add((i, j))
            square[i][j] += h
            square[j][i] -= h
            balance[i] += h
            balance[j] -= h
        assert not any(balance.values())
    assert edges == set(EDGES)
    assert tuple(square[i][i] for i in ROWS) == LINE
    lines = square+list(zip(*square, strict=True))
    assert all(sum(line) == sum(LINE) for line in lines)
    for k in ROWS:
        assert sum(square[i][(2*k-i) % 13] for i in ROWS) == 13*LINE[k]
    primes = {p for row in square for p in row}
    assert len(primes) == 169 and all(fmpz(p).is_prime() for p in primes)
    print("Sum, unique primes, radius", sum(LINE), len(primes), max(row[0] for row in cover))
    return square


def main():
    distances = pairs()
    print("Sixth distances", [ds[5] for ds in distances])
    cyclic = minimize(distances, CYCLIC, 9600)
    cyclic_radius = max(row[0] for row in cyclic)
    print("Cyclic radius", cyclic_radius)
    cover = minimize(distances, combinations(ROWS, 4), cyclic_radius)
    square = build(cover)
    with Path(__file__).with_suffix(".csv").open("w", newline="") as out:
        writer(out, lineterminator="\n").writerows(square)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact checks")
    main()
