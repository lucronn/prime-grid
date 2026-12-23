"""Recover the order of named primes from a subset of directed square tests."""

from collections import Counter
from itertools import combinations, permutations

import numpy as np

from prime_thirteen_residues_check import (
    ORIGINAL, PAIRS, ROWS, records, square_table, witnesses,
)


FORWARD = tuple(ROWS)
REVERSE = FORWARD[::-1]
FIRST = (0, 1, 2)
LAST = (12, 11, 10)
FOUR = (1, 6, 9, 12)


def outsider_rows(selected):
    return tuple(i for i in ROWS if i not in selected)


def tables_from_powers():
    words = witnesses()
    original = words.index(square_table(*ORIGINAL))
    tables = np.zeros((len(words), 13, 13), dtype=np.uint8)
    for code, word in enumerate(words):
        for bit, (i, j) in enumerate(PAIRS):
            tables[code, i, j] = (word >> bit) & 1
    return tables, original


def reverse_census(tables, original):
    reverse, = np.flatnonzero(np.all(tables == tables[original, ::-1, ::-1], axis=(1, 2)))
    assert (original, reverse) == (19, 236)
    observed = Counter()
    for length, first, step, last in records("prime_thirteen.csv", "length,first,step,last"):
        assert first + (length-1)*step == last
        for i in range(length-12):
            observed[square_table(first + i*step, step)] += 1
    for code, count in ((original, 1), (reverse, 0)):
        word = sum(int(tables[code, i, j]) << k for k, (i, j) in enumerate(PAIRS))
        assert observed[word] == count
        print("Census windows with code", code, count)
    assert observed.total() == 596


def triples(tables, original):
    """Try every ordered placement of three named rows in every template."""
    placements = list(permutations(ROWS, 3))
    selected = np.array(placements)
    other = np.array([outsider_rows(p) for p in placements])
    both = tables + 2*tables.transpose(0, 2, 1)
    bits = np.left_shift(np.uint64(1), np.arange(64, dtype=np.uint64))
    keys = np.empty((len(tables), len(placements)), dtype=np.uint64)
    ordered = {edge: [] for edge in (FIRST, LAST)}
    for start in range(0, len(tables), 64):
        block = both[start:start+64]
        labels = np.zeros((len(block), *other.shape), dtype=np.uint8)
        for k in range(3):
            labels |= block[:, selected[:, k, None], other] << (2*k)
        # A ten-bit set uniquely specifies all ten outsider labels up to
        # permutation. Fewer set bits permit a transposition of two names.
        keys[start:start+len(block)] = np.bitwise_or.reduce(bits[labels], axis=2)
        for edge in ordered:
            ordered[edge].extend(map(bytes, labels[:, placements.index(edge)]))

    frequencies = np.sort(keys.ravel())
    recovered = {}
    for edge, opposite in ((FIRST, LAST), (LAST, FIRST)):
        left = keys[:, placements.index(edge)]
        total = np.searchsorted(frequencies, left, side="right") - np.searchsorted(frequencies, left)
        direct = Counter(ordered[edge])
        reverse = Counter(row[::-1] for row in ordered[opposite])
        unique = set()
        recovered[edge] = set()
        for code, row in enumerate(ordered[edge]):
            if len(set(row)) < 10:
                continue
            unique.add(code)
            # Count placements and codes separately from orderings. Several
            # codes could in principle yield exactly the same labeled data.
            assert reverse[row] > 0
            expected = direct[row] + reverse[row]
            assert 2 <= expected <= total[code]
            if total[code] == expected:
                recovered[edge].add(code)
        assert unique == recovered[edge] and len(unique) == 28
        assert original in recovered[edge] and total[original] == 2
        print("Selected", edge, "distinct outsider labels", len(unique),
              "order recovered", len(recovered[edge]), "original labels", list(ordered[edge][original]))
    assert len(recovered[FIRST] & recovered[LAST]) == 16
    print("Both, either", len(recovered[FIRST] & recovered[LAST]),
          len(recovered[FIRST] | recovered[LAST]))
    return recovered[FIRST] & recovered[LAST]


def four_rows(tables, original):
    """Filter unordered four-row sets by the four external row totals."""
    outside = outsider_rows(FOUR)
    answers = tables[original][np.ix_(FOUR, outside)]
    target = tuple(map(int, answers.sum(axis=1)))
    target_labels = tuple(map(bytes, answers.T))
    assert len(set(target_labels)) == len(outside)

    sets = list(combinations(ROWS, 4))
    selected = np.array(sets)
    # Subtract the internal four-by-four block from each complete row sum.
    # The diagonal contributes zero to both quantities.
    degrees = tables.sum(axis=2, dtype=np.int16)[:, selected].copy()
    for j in range(4):
        degrees -= tables[:, selected, selected[:, j, None]]
    possible = np.all(np.sort(degrees, axis=2) == sorted(target), axis=2)
    fits = []
    for code, index in zip(*np.nonzero(possible), strict=True):
        rows = sets[index]
        unused = outsider_rows(rows)
        counts = tuple(degrees[code, index])
        for perm in permutations(range(4)):
            if tuple(counts[k] for k in perm) != target:
                continue
            anchors = tuple(rows[k] for k in perm)
            columns = tables[code][np.ix_(anchors, unused)].T
            lookup = {bytes(column): i for i, column in zip(unused, columns, strict=True)}
            if lookup.keys() != set(target_labels):
                continue
            order = dict(zip(FOUR, anchors, strict=True))
            order.update((name, lookup[label]) for name, label in zip(outside, target_labels, strict=True))
            fits.append((int(code), tuple(order[i] for i in ROWS)))
    orders = {order for _, order in fits}
    print("External row totals", target, "candidate sets", int(possible.sum()),
          "fits", len(fits), "orders", len(orders))
    assert (len(fits), len(orders)) == (16, 10)
    for order in sorted(orders):
        print("Order", order, "codes", [c for c, p in fits if p == order])
    decisive = {}
    for i, j in PAIRS:
        retained = [(code, order) for code, order in fits
                    if tables[code, order[i], order[j]] == tables[original, i, j]]
        if {order for code, order in retained} == {FORWARD, REVERSE}:
            decisive[i, j] = len(retained)
    assert Counter(decisive.values()) == {2: 1, 4: 13} and decisive[1, 12] == 2
    print("Tests leaving only two orders and their counts of code-order pairs", decisive)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    tables, original = tables_from_powers()
    reverse_census(tables, original)
    triples(tables, original)
    four_rows(tables, original)
