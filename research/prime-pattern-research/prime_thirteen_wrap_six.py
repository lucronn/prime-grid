"""Certify the minimum number of fixed line sums that recover a prime table."""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations
from math import comb
from pathlib import Path

import numpy as np

from prime_thirteen_wrap import CENTER, EXTRA, N, offsets, sums

# Centered row and column indices. Five lines through the center and
# the line parallel to the main diagonal, one cell to the right.
SIX = [(s, 0) for s in range(2, 7)] + [(1, 1)]


def switches(curves, known, extras):
    """Find hard pairs that agree on all but two entries of one layer."""
    key = np.unique(known, axis=0, return_inverse=True)[1].ravel()
    ids = np.array([np.unique(v, axis=0, return_inverse=True)[1].ravel()
                    for v in curves.transpose(1, 0, 2)])
    witnesses = {}
    for j in range(6):
        # Keep one example for every pair of interchangeable curves.
        rest = np.vstack((key, np.delete(ids, j, axis=0)))
        idx = np.lexsort(rest)
        starts = np.flatnonzero(np.any(np.diff(rest[:, idx], axis=1), axis=0))+1
        pairs = {}
        for group in np.split(idx, starts):
            if len(group) < 2:
                continue
            for x, y in combinations(group.tolist(), 2):
                label = tuple(sorted((int(ids[j, x]), int(ids[j, y]))))
                pairs[label] = (x, y)
        a, b = np.array(list(pairs.values())).T
        mask = (curves[a, j] != curves[b, j]).sum(axis=1) == 2
        for x, y in zip(a[mask], b[mask], strict=True):
            choices = np.flatnonzero(extras[x] != extras[y])
            assert len(choices) == 23
            bits = sum(1 << k for k in choices.tolist())
            witnesses[bits] = (int(x), int(y))
    return witnesses


def last_choices(blocks, n, start, pending, missed):
    # Each bit of pending represents a pair that remains indistinguishable.
    # Intersect the sets of possible final lines for all remaining pairs.
    if n == 1:
        available = ((1 << len(EXTRA))-1) ^ ((1 << start)-1)
        while pending and available:
            bit = pending & -pending
            available &= blocks[bit.bit_length()-1]
            pending ^= bit
        while available:
            bit = available & -available
            yield (bit.bit_length()-1,)
            available ^= bit
        return
    for j in range(start, len(EXTRA)-n+1):
        for tail in last_choices(blocks, n-1, j+1, pending & missed[j], missed):
            yield (j, *tail)


def possible(blocks):
    missed = [sum(1 << i for i, row in enumerate(blocks) if not row & (1 << j))
              for j in range(len(EXTRA))]
    return last_choices(blocks, 5, 0, (1 << len(blocks))-1, missed)


def equal_neighbors(rows):
    # For any repeated key, a sorted pair of adjacent keys agrees.
    order = np.lexsort(rows.T)
    idx = np.flatnonzero(np.all(np.diff(rows[order], axis=0) == 0, axis=1))
    return order[idx], order[idx+1]


def last_bit(curves, known, extras):
    first = extras[:, [EXTRA.index(line) for line in SIX[:5]]]
    last = 13*CENTER + 6*extras[:, EXTRA.index(SIX[-1])].astype(np.int64)
    for original in (True, False):
        rows = np.column_stack((known, first)) if original else first
        a, b = equal_neighbors(rows)
        assert not np.intersect1d(a, b).size  # Every nonsingleton is a pair.
        print("Original averages available, tied pairs", original, len(a))
        choices = np.flatnonzero(np.all(extras[a] != extras[b], axis=0))
        print("Resolving lines", [EXTRA[i] for i in choices])
        if original:
            changes = Counter()
            for delta in (curves[b] - curves[a]).transpose(0, 2, 1):
                sign = int(np.sign(delta[delta != 0][0]))
                pattern = tuple((int(i)-6, int(j)+1, sign*6*int(delta[i, j]))
                                for i, j in np.argwhere(delta))
                changes[pattern] += 1
            print("Switches up to sign", changes.most_common())
        low = np.minimum(last[a], last[b])
        high = np.maximum(last[a], last[b])
        for diff in np.unique(high-low):
            values = low[high-low == diff]
            residues = (values-210) % 792
            print("Difference, count, maximum mod 30, shifted residue range",
                  diff, len(values), max(values % 30), min(residues), max(residues))
        # With the 28 averages the second quotient is unnecessary.
        answer = last//30
        if not original:
            answer += (last-210)//792
        assert np.all((answer[a]-answer[b]) % 2 == 1)
        assert not len(equal_neighbors(np.column_stack((rows, answer % 2)))[0])
        print("Keys with one final bit", len(rows))


def certify(curves, known, extras, path):
    constraints = switches(curves, known, extras)
    candidates = list(possible(sorted(constraints)))
    print("Two-row masks, five-sets, possible after masks",
          len(constraints), comb(len(EXTRA), 5), len(candidates))
    assert len(constraints) == 89 and len(candidates) == 52
    pairs = set(constraints.values())
    for selected in candidates:
        a, b = equal_neighbors(np.column_stack((known, extras[:, selected])))
        assert len(a) > 0, selected
        pairs.add((int(a[0]), int(b[0])))
    print("All five-sets fail. Witness pairs", len(pairs))
    if path:
        path.write_text("".join(f"{a+1} {b+1}\n" for a, b in sorted(pairs)))

    indices = [EXTRA.index(line) for line in SIX]
    for count in range(1, 7):
        selected = extras[:, indices[:count]]
        a, b = equal_neighbors(selected)
        x, y = equal_neighbors(np.column_stack((known, selected)))
        print("Line, distinct keys alone, distinct with 28", SIX[count-1], N-len(a), N-len(x))
        if count == 5:
            print("Example missed by center lines with 28", x[0]+1, y[0]+1)
        if count == 6:
            assert len(a) == len(x) == 0
    last_bit(curves, known, extras)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--pairs", type=Path, help="write one-based viewer pairs for independent replay")
    args = parser.parse_args()
    curves = offsets()
    certify(curves, *sums(curves), args.pairs)
