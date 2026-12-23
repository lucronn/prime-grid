"""Trace crossings formed by choosing one prime in each row of a two-column strip."""
from collections import Counter
from itertools import product

import numpy as np
from flint import fmpz

from prime_thirteen_ranks_disjoint import (GAP, OFFSETS, RESIDUES, SIZE, START, crossings,
                                          fits, prime_grid, prime_list)


def paired_columns(raw, gap=2):
    assert 0 < gap < GAP
    # A column not coprime to the step can only contribute a prime <= 13.
    small = set()
    for start in range(1, 14):
        if all(any(fmpz(start+i*GAP+x).is_prime() for x in (0, gap)) for i in range(13)):
            small.add(start)
    lookup = {x: i for i, x in enumerate(RESIDUES)}
    left = np.array([i for i, x in enumerate(RESIDUES) if (x+gap) % GAP in lookup], dtype=int)
    right = np.array([lookup[(RESIDUES[i]+gap) % GAP] for i in left], dtype=int)
    wrap = (RESIDUES[left]+gap)//GAP
    starts = set(small)
    ways = Counter()
    for first in range(0, len(left), 48):
        sl = slice(first, first+48)
        def read(columns):
            return ((raw[:, columns//8] >> (columns % 8).astype(np.uint8)) & 1).astype(bool)

        a, b = read(left[sl]), read(right[sl])
        for c in np.flatnonzero(wrap[sl]):
            b[:-1, c] = b[1:, c]
            b[-1, c] = False
        union = a | b
        full = union[:-12].copy()
        for j in range(1, 13):
            full &= union[j:j+len(full)]
        # A second scan counts successive rows back to the last empty pair.
        row = np.arange(len(union))[:, None]
        last_gap = np.maximum.accumulate(np.where(union, -1, row), axis=0)
        assert np.array_equal(full, (row-last_gap >= 13)[12:])
        for r, c in zip(*np.nonzero(full), strict=True):
            start = int(r*GAP+RESIDUES[left[first+c]])
            if start+12*GAP+gap > SIZE:
                continue
            starts.add(start)
            ways[int((a[r:r+13, c] & b[r:r+13, c]).sum())] += 1
    print("Separation, residue pairs, small, full, double rows", gap, len(left), small, len(starts), ways)
    return sorted(starts)


def selections(primes, starts, gap=2):
    sources, rows = [], []
    for start in starts:
        targets = (start+OFFSETS[:, None]+[0, gap]).astype(primes.dtype)
        idx = primes.searchsorted(targets)
        valid = primes[np.minimum(idx, len(primes)-1)] == targets
        choices = [(r[ok]+1).tolist() for r, ok in zip(idx, valid, strict=True)]
        assert all(choices)
        single = {tuple(idx[:, side]+1) for side in (0, 1) if valid[:, side].all()}
        for line in product(*choices):
            if line in single:
                assert start in (START-gap, START)
                continue
            sources.append(start)
            rows.append(line)
    return np.array(sources, dtype=int), np.array(rows, dtype=int).reshape(-1, 13)


def original_twins():
    """Repeat all 32 choices using a direct local prime list including every twin."""
    targets = START+OFFSETS
    local = np.array([n for n in range(START-1000, START+12*GAP+1001, 2) if fmpz(n).is_prime()])
    positions = local.searchsorted(targets)
    assert np.array_equal(local[positions], targets)
    twins = np.flatnonzero(local[positions-1] == targets-2)
    assert (twins+1).tolist() == [1, 3, 7, 8, 10]
    original_rank, original_value = fits(local, targets, tuple(map(int, positions+1)))
    for flags in product((0, 1), repeat=len(twins)):
        chosen = positions.copy()
        chosen[twins] -= flags
        rank, value = fits(local, local[chosen], tuple(map(int, chosen+1)))
        assert value == original_value
        if flags[4]:
            assert not rank[3] and rank[0] == 23
        else:
            assert rank == original_rank
        assert (value[1]+6*value[2] == chosen[6]+1) == (not flags[2])
    print("Lower twins", local[positions[twins]-1].tolist())


def main():
    original_twins()
    _, raw = prime_grid(1, SIZE)
    starts = paired_columns(raw)
    primes = prime_list(raw)
    sources, rows = selections(primes, starts)
    results = Counter()
    groups = Counter()
    print("Mixed selections involving original", sum((sources == START) | (sources == START-2)))
    for _, start, moves, rank_step, value_step in crossings(primes, sources, rows):
        right = tuple(i for i, _ in moves)
        count = min(len(right), 13-len(right))
        panel = "original" if start in (START-2, START) else "other"
        results[panel, count] += 1
        groups[start] += 1
        print("Crossing", start, "right rows", right, "cost", count, "steps", rank_step, value_step)
        assert start == START-2 and (rank_step, value_step) == (1815, 1814)
        assert set(range(1, 14))-set(right) <= {1, 3, 8}
    assert len(rows) == 7583 and groups == {START-2: 7}
    print("Choices by minimum changes", results)
    print("Crossings by start", groups)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
