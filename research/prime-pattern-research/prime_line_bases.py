"""Check the shape and count of 13-term lines in the unscreened GFN bases."""

from itertools import combinations
from math import comb, gcd, lcm, prod

import numpy as np

import gfn_discovery_parity_grid as grid

R = 1 << 19
P = 3*5*7*11*13
FIELDS = grid.VARIABLE


def multiplier_patterns():
    assert 5*13 > len(FIELDS) == 58
    assert all(q % R == 1 and 1545 <= q//R <= 2070 for q in FIELDS)
    assert 5*grid.HIGH < 7*grid.LOW
    assert 2*319*528 < R
    # Reverse the line if necessary so that d increases.
    patterns = []
    fixed = []
    for step in (6, 12):
        for d in range(458, 639-12*step, 2):
            if d % 3 == 0:
                continue
            row = range(d, d+13*step, step)
            patterns.append((lcm(*row), sum(gcd(n, P) == 1 for n in row)))
            if grid.RATIO*grid.LOW*row[-1]**2 <= grid.T*d:
                fixed.append((d, step))
    print("Changing multiplier patterns, minimum LCM, minimum units",
          len(patterns), *map(min, zip(*patterns)))
    assert min(x for x, _ in patterns) > 638**2*528
    assert min(y for _, y in patterns) == 6
    assert fixed == [(d, 6) for d in range(458, 509, 2) if d % 3]
    print("Fixed products, possible start/step pairs", len(fixed))
    return fixed


def check_subsets(s):
    # Encode (product mod P, sum of k) in one integer, with no carry.
    stride = 1 << 14
    labels = np.array(FIELDS, dtype=np.int64)
    indices = np.fromiter(combinations(range(len(FIELDS)), s), dtype=np.dtype((np.int16, s)),
                          count=comb(len(FIELDS), s))
    groups = labels[indices]
    sums = (groups//R).sum(axis=1)
    residues = np.ones(len(groups), dtype=np.int64)
    for q in groups.T:
        residues = residues*(q % P) % P
    keys = residues*stride+sums
    unique, counts = np.unique(keys, return_counts=True)
    large = unique[counts >= 6]
    for key in large:
        matches = indices[keys == key]
        assert len(matches) == 6 and len(np.unique(matches)) < 6*s
    # A constant d requires a full 13-term progression of distinct sums
    # at one residue, or 13 occurrences in a single bucket.
    distinct = unique % stride
    boundaries = np.flatnonzero(np.diff(unique//stride))+1
    for values in np.split(distinct, boundaries):
        if len(values) < 13:
            continue
        available = set(map(int, values))
        for left, right in combinations(values.tolist(), 2):
            if left+12*(right-left) <= values[-1]:
                assert any(left+j*(right-left) not in available for j in range(2, 13))
    print("Subset size, groups, max bucket, at least six", s, len(keys), counts.max(), len(large))


def ranked(columns, rows, allowed):
    # Unique owners, indexed by the unordered set of five fields and d mod 6.
    size = comb(len(FIELDS), 5)
    masks = np.zeros((2, size), dtype=np.uint32)
    bits = grid.unpack(row.unique for row in rows)
    for j, _, rank in grid.family_ranks(columns, rows, bits):
        d = rows[j].d
        masks[d % 6//2-1, rank] |= 1 << (d//6-76)
    assert int(np.bitwise_count(masks).sum()) == 5_801_814
    run = masks.copy()
    for i in range(1, 13):
        run &= masks >> i
    possible = [0, 0]
    for d, step in allowed:
        assert step == 6
        possible[d % 6//2-1] |= 1 << (d//6-76)
    for saved, pattern in zip(run, possible):
        assert not np.any(saved & np.uint32(0xffffffff ^ pattern))
    windows = int(np.bitwise_count(run).sum())
    groups = int(np.bitwise_count(run & ~(run << 1)).sum())
    return windows, windows+12*groups


def by_product(columns, rows):
    # Original presentations. Deduplicate with exact integer products
    # and retain only the previous multiplier's consecutive run lengths.
    windows = covered = maximum = 0
    presented = grid.unpack(row.raw for row in rows)
    for residue in (2, 4):
        previous = {}
        for d in range(456+residue, 639, 6):
            current = {}
            for j, row in enumerate(rows):
                if row.d != d:
                    continue
                pair = row.key//d
                for col in np.flatnonzero(presented[j]):
                    key = pair*columns[col][0]
                    current[key] = previous.get(key, 0)+1
            maximum = max(maximum, max(current.values()))
            for length in current.values():
                if length >= 13:
                    windows += 1
                    covered += 13 if length == 13 else 1
            previous = current
    print("Longest progression at fixed S and multiplier step six", maximum)
    assert maximum == 15
    return windows, covered


def main():
    allowed = multiplier_patterns()
    for s in range(1, 5):
        check_subsets(s)
    columns = grid.axis()
    rows = grid.select(columns)
    result = ranked(columns, rows, allowed)
    print("13-term windows, distinct bases covered", *result)
    assert result == by_product(columns, rows) == (57_288, 451_380)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic and independent count checks")
    main()
