"""Check the shared --pivots tables and their 13 two-pivot examples.

Run with Python 3.10+ and assertions enabled. The rows give the costs in
field order 2070,2067,2049,2015,2010. Columns are the six pivot choices.
"""

from argparse import ArgumentParser
from collections import Counter
from itertools import combinations
import json
from math import gcd
from pathlib import Path
import re


PIVOTS = (2105, 2102, 2097, 2090, 2084, 2081)
SLOTS = range(len(PIVOTS))
PAIRS = tuple(combinations(SLOTS, 2))
# In lexicographic slot-pair order, settings costing 23 through 30 products.
PAIR_COSTS = (
    (13, 455, 28, 57, 30, 30, 16, 3),
    (0, 27, 159, 345, 30, 46, 18, 7),
    (0, 31, 247, 299, 35, 19, 1, 0),
    (0, 10, 239, 271, 41, 53, 16, 2),
    (0, 28, 222, 328, 27, 14, 13, 0),
    (0, 1, 18, 180, 270, 121, 32, 10),
    (0, 7, 33, 277, 228, 64, 21, 2),
    (0, 8, 15, 202, 278, 93, 32, 4),
    (0, 2, 43, 191, 275, 101, 19, 1),
    (0, 5, 22, 48, 153, 242, 105, 57),
    (0, 0, 1, 32, 148, 259, 171, 21),
    (0, 2, 31, 42, 76, 181, 214, 86),
    (0, 5, 21, 55, 209, 246, 87, 9),
    (0, 53, 18, 33, 158, 218, 124, 28),
    (0, 4, 41, 26, 143, 244, 166, 8),
)


def read(path, size, histogram, per_field):
    panel = {}
    for line in path.read_text().splitlines():
        columns = line.split()
        assert len(columns) == 11
        scales, rows = tuple(map(int, columns[:6])), columns[6:]
        assert scales not in panel and min(scales) > 0 and sum(scales) <= 2615
        assert all(re.fullmatch(r"[456]{6}", row) for row in rows)
        panel[scales] = rows
    assert len(panel) == size
    assert Counter("".join("".join(rows) for rows in panel.values())) == histogram
    for column, expected in zip(zip(*panel.values(), strict=True), per_field, strict=True):
        counts = Counter("".join(column))
        assert tuple(counts[r] for r in "456") == expected
    return panel


def minima(rows, slots):
    return "".join(min(row[j] for j in slots) for row in rows)


def cost(rows, slots):
    return sum(map(int, minima(rows, slots)))


def shared(rows):
    """Some pivot attains four products in at least two distinct fields."""
    return any(column.count("4") >= 2 for column in zip(*rows, strict=True))


def examples(panel):
    assert all(minima(rows, SLOTS).count("4") == 3 and shared(rows) for rows in panel.values())
    assert sum(gcd(*s) == 1 for s in panel) == 504
    repeated = [sum(minima(rows, (i,)).count("4") == 2 for rows in panel.values()) for i in SLOTS]
    assert repeated == [507, 28, 1, 48, 2, 46]
    coverage = []
    for pair, expected in zip(PAIRS, PAIR_COSTS, strict=True):
        hist = Counter(cost(rows, pair) for rows in panel.values())
        assert tuple(hist[i] for i in range(23, 31)) == expected
        coverage.append(sum(minima(rows, pair).count("4") == 3 for rows in panel.values()))
    assert coverage == [464, 27, 21, 8, 26, 0, 7, 8, 2, 5, 0, 2, 5, 53, 4]
    assert all(sum(minima(rows, pair).count("4") == 3 for pair in PAIRS) == 1
               for rows in panel.values())
    one = Counter(min(cost(rows, (i,)) for i in SLOTS) for rows in panel.values())
    two = Counter(min(cost(rows, pair) for pair in PAIRS) for rows in panel.values())
    free = Counter(cost(rows, SLOTS) for rows in panel.values())
    assert one == {25: 159, 26: 473}
    assert two == {23: 13, 24: 619}
    assert free == {23: 33, 24: 599}
    winners = []
    for scales, rows in sorted(panel.items()):
        best = [pair for pair in PAIRS if cost(rows, pair) == 23]
        if best:
            assert [tuple(PIVOTS[i] for i in pair) for pair in best] == [(2105, 2102)]
            winners.append([list(scales), rows])
    assert len(winners) == 13 and sum(gcd(*s) == 1 for s, _ in winners) == 9
    assert len({tuple(x//gcd(*s) for x in s) for s, _ in winners}) == 9
    assert Counter(minima(rows, (0, 1)) for _, rows in winners) == {"44456": 9, "44645": 2, "44465": 2}
    totals = Counter(cost(rows, pair) for _, rows in winners for pair in PAIRS)
    assert totals.total() == 195 and min(totals) == 23
    assert totals == {23: 13, 24: 1, 25: 56, 26: 37, 27: 34, 28: 27, 29: 20, 30: 7}
    swaps = [(s, pair, minima(rows, pair)) for s, rows in winners for pair in PAIRS if pair != (0, 1)]
    assert len(swaps) == 182
    close = [(s, tuple(PIVOTS[i] for i in pair), m) for s, pair, m in swaps if sum(map(int, m)) == 24]
    assert close == [([285, 348, 729, 60, 68, 33], (2102, 2097), "44655")]
    return winners


def controls(panel, disjoint_file, joined_file):
    disjoint = read(disjoint_file, 336, {"4": 1012, "5": 1765, "6": 7303}, (
        (339, 835, 842), (267, 262, 1487), (282, 583, 1151), (102, 71, 1843), (22, 14, 1980)))
    joined = read(joined_file, 44, {"4": 88, "5": 15, "6": 1217}, (
        (28, 8, 228), (17, 4, 243), (13, 0, 251), (12, 1, 251), (18, 2, 244)))
    for data, strong, expected in ((disjoint, 3, {23: 23, 24: 313}),
                                   (joined, 2, {24: 1, 25: 6, 26: 37})):
        assert all(minima(rows, SLOTS).count("4") == strong for rows in data.values())
        assert Counter(cost(rows, SLOTS) for rows in data.values()) == expected
    qualifying = {s: rows for s, rows in disjoint.items() if shared(rows)}
    common = {s: panel[s] for s in panel.keys() & disjoint.keys()}
    assert len(qualifying) == 254 and common == qualifying
    assert not (panel.keys() & joined.keys())


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("ranks", type=Path)
    parser.add_argument("--controls", type=Path, nargs=2, metavar=("DISJOINT", "JOINED"))
    parser.add_argument("--emit", action="store_true", help="print only the JSON data for the page")
    args = parser.parse_args()
    panel = read(args.ranks, 632, {"4": 1900, "5": 3967, "6": 13093}, (
        (636, 1622, 1534), (568, 927, 2297), (559, 1320, 1913), (137, 83, 3572), (0, 15, 3777)))
    winners = examples(panel)
    if args.controls:
        controls(panel, *args.controls)
    if args.emit:
        print(json.dumps(winners, separators=(",", ":")))
        return
    page = Path(__file__).with_name("gfn_family_four_sign_pell24.html").read_text()
    encoded, = re.findall(r"^\s*const pivotCases = (.+);\s*$", page, flags=re.MULTILINE)
    assert json.loads(encoded) == winners
    print("Across 632 settings, one pivot needs at least 25 products. Two or more need at least 23.")
    print("13 two-pivot winners in the page, 9 primitive. All require 2105 and 2102.")
    print("Of 182 swaps, only setting 1 at 2102 and 2097 costs 24. All 195 choices cost at least 23.")
    if args.controls:
        print("Both control panels passed. The shared-pivot intersection contains 254 of 336 settings.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main()
