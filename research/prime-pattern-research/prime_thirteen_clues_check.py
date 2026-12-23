"""Independent complete-grid check of the positive square clues on the thirteen."""

from argparse import ArgumentParser
from itertools import combinations, product
from math import gcd, isqrt, prod
from pathlib import Path

import numpy as np

from prime_thirteen_copies_check import D, MATCHES, PERIOD, ROWS, original, positive_mask

GRID = 536_838_145
LAST_START = GRID - 12*D
TARGET = MATCHES[0]
YES = sorted(original())
COLUMNS = (7, 9, 11, 12)
CROSS = (2, 5, 12)
SMALL = (2, 3, 5, 7, 11, 13)


def on_lines(positions, cross=False):
    return [(i, j) for i, j in YES if j+1 in positions or (cross and i+1 in positions)]


def bitmask(indices):
    return sum(1 << i for i in indices)


def required(cells):
    return [bitmask(j for r, j in cells if r == i) for i in ROWS]


def check_nonunits(cells):
    # A multiple of q as start always has a full row class divisible by q².
    # Some selected column outside that class must have q-adic order one.
    for q in SMALL:
        assert {i % q for i, j in cells if (j-i) % q} == set(range(q))


def units(table, cells):
    """All possible odd, coprime starts, by tiny square tables and reciprocity."""
    residues = np.flatnonzero(np.gcd(np.arange(PERIOD), D) == 1)
    for i, wanted in enumerate(required(cells)):
        allowed = table[(residues + i*D) % PERIOD] >> (12-i)
        residues = residues[(allowed & wanted) == wanted]
    return residues


def divisors(bound):
    prime = np.ones(bound+1, dtype=bool)
    prime[:2] = False
    for p in range(2, isqrt(bound)+1):
        if prime[p]:
            prime[p*p::p] = False
    return [int(p) for p in np.flatnonzero(prime) if p > 13]


def roots(residues, blocks, table, primes):
    """Factor each possible row and intersect its prime divisors' square tables."""
    # The same row values reappear four rows later, shifted by one block.
    remaining = (residues + PERIOD*np.arange(blocks+3)[:, None]).astype(np.uint32)
    masks = np.full_like(remaining, table[1])
    for p in primes:
        first = (-residues * pow(PERIOD, -1, p)) % p
        if p >= len(remaining):
            cols, = np.nonzero(first < len(remaining))
            rows = first[cols]
        else:
            indices = first + np.arange(0, len(remaining), p)[:, None]
            offsets, cols = np.nonzero(indices < len(remaining))
            rows = indices[offsets, cols]
        masks[rows, cols] &= table[p]
        powers = remaining[rows, cols] // p
        more = powers % p == 0
        while more.any():
            powers[more] //= p
            more = powers % p == 0
        remaining[rows, cols] = powers
    # The cofactor is one or a prime. All gaps are units, so roots lift.
    masks &= table[remaining % PERIOD]
    return masks


def groups(cells):
    """Coalesce signed gaps differing by a square factor on a single row."""
    by_gap = {}
    for i, j in cells:
        gap = j-i
        for t in (2, 3):
            if gap % (t*t) == 0:
                gap //= t*t
        by_gap.setdefault((i, gap), []).append((i, j))
    return list(by_gap.values())


def projection(i, clues):
    """Map a row of unsuccessful columns to the affected clue groups."""
    columns = np.arange(1 << 13)
    output = np.zeros(len(columns), dtype=np.uint64)
    for k, group in enumerate(clues):
        r, j = group[0]
        if r == i:
            output[columns & (1 << j) != 0] |= 1 << k
    return output


def census(residues, table, primes, choices, last_start=LAST_START, *, first_block=0):
    residues = residues + first_block*PERIOD
    blocks = last_start//PERIOD + 1 - first_block
    starts = residues + PERIOD*np.arange(blocks)[:, None]
    keep = (starts <= last_start) & (starts != TARGET)
    failed_cols = np.zeros_like(starts, dtype=np.uint16)
    failed_rows = np.zeros_like(failed_cols)
    losses = [np.zeros_like(starts, dtype=np.uint64) for _ in choices]
    positive = required(YES)
    for shift in range(4):
        masks = roots(residues + shift*D, blocks, table, primes)
        for i in range(shift, 13, 4):
            available = masks[i//4:i//4+blocks] >> (12-i)
            bad = (positive[i] & ~available).astype(np.uint16)
            failed_cols |= bad
            failed_rows[bad != 0] |= 1 << i
            for clues, loss in zip(choices, losses, strict=True):
                loss |= projection(i, clues)[bad]
    assert not failed_cols[starts == TARGET].any()
    return (starts[keep], failed_cols[keep], (failed_cols | failed_rows)[keep],
            *(loss[keep] for loss in losses))


def winning_lines(losses, size):
    """Check every set up through the claimed minimum, recording all ties."""
    support = np.flatnonzero(np.bincount(losses))
    winners = []
    for k in range(1, size+1):
        for indices in combinations(ROWS, k):
            if (support & bitmask(indices)).all():
                winners.append(tuple(i+1 for i in indices))
    return winners


def maximum_deletions(width, losses):
    """Enumerate every possible deletion after marking compulsory clues."""
    assert 0 not in losses
    singles = np.unique(losses[(losses & (losses-1)) == 0])
    forced = sum(map(int, singles))
    losses = losses[(losses & forced) == 0]
    optional = [k for k in range(width) if not forced & (1 << k)]
    assert len(optional) <= 25
    compact = np.zeros(len(losses), dtype=np.uint32)
    for index, k in enumerate(optional):
        compact[losses & (1 << k) != 0] |= 1 << index

    # A deletion is invalid if it contains every failure of some rival.
    invalid = np.zeros(1 << len(optional), dtype=bool)
    invalid[compact] = True
    for index in range(len(optional)):
        pairs = invalid.reshape(-1, 2, 1 << index)
        pairs[:, 1] |= pairs[:, 0]
    valid = np.flatnonzero(~invalid)
    sizes = np.bitwise_count(valid)
    largest = int(sizes.max())
    winners = valid[sizes == largest]
    return optional, winners, len(valid)


def minimize(clues, losses, table, tested, expected, expected_kinds, expected_count):
    optional, winners, valid_count = maximum_deletions(len(clues), losses)
    assert len(clues)-int(winners[0]).bit_count() == expected
    assert len(winners) == expected_kinds

    # The lower bound used only matching unit classes. Verify every concrete
    # minimum individually on the whole grid, including nonunit starts.
    total = 0
    for removed in winners:
        deleted = {k for t, k in enumerate(optional) if removed & (1 << t)}
        kept = [group for k, group in enumerate(clues) if k not in deleted]
        for cells in product(*kept):
            check_nonunits(cells)
            permitted = units(table, cells)
            assert np.isin(permitted, tested).all()
            total += 1
    assert total == expected_count
    print("Groups, forced, valid deletions, minimum, kinds, concrete lists",
          len(clues), len(clues)-len(optional), valid_count, expected, len(winners), total)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--export", type=Path, metavar="PATH",
                        help="write packed uint64 triples (start, first 63 losses, last 3 losses)")
    args = parser.parse_args()
    assert prod(SMALL) == D and len(YES) == 87
    table = np.zeros(PERIOD, dtype=np.uint32)
    for r in range(1, PERIOD, 2):
        if gcd(r, D) == 1:
            table[r] = positive_mask(r)
    assert len(units(table, [])) == 23040
    four = on_lines(COLUMNS)
    three = on_lines(CROSS, cross=True)
    check_nonunits(four)
    check_nonunits(three)
    main_classes = units(table, YES)
    tested = units(table, [cell for cell in YES if abs(cell[0]-cell[1]) != 11])
    extra = np.setdiff1d(tested, main_classes)
    assert len(main_classes) == len(extra) == 180
    for cells in (four, three):
        assert np.array_equal(units(table, cells), main_classes)
    primes = divisors(isqrt(GRID + 2*PERIOD))
    choices = [groups(four), groups(three)]
    export = []
    if args.export is not None:
        all_clues = groups(YES)
        assert len(all_clues) == 66
        assert all((group[0][0] < 12) == (k < 63) for k, group in enumerate(all_clues))
        export = [all_clues[:63], all_clues[63:]]
    primary = census(main_classes, table, primes, choices + export)
    assert len(primary[0]) == 803911
    if export:
        records = np.stack([primary[0].astype(np.uint64), *primary[-2:]], axis=1)
        assert (records[:, 1] | records[:, 2]).all()
        records.tofile(args.export)
        primary = primary[:-2]
        del records
    assert winning_lines(primary[1], 4) == [COLUMNS]
    triples = winning_lines(primary[2], 3)
    assert triples == [CROSS, (4, 6, 9), (4, 9, 11)]
    later = census(extra, table, primes, choices)
    assert len(later[0]) == 803908
    for triple in triples[1:]:
        matches = later[0][later[2] & bitmask(i-1 for i in triple) == 0]
        assert 15_724_183 in matches
        print("Crosshair, rivals, earliest", triple, len(matches), matches.min())
    print("Unique columns and crosshairs", COLUMNS, CROSS)
    for index, expected in enumerate(((24, 2, 16), (22, 78, 166))):
        losses = np.concatenate([primary[3+index], later[3+index]])
        minimize(choices[index], losses, table, tested, *expected)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main()
