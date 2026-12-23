"""Independent census of mirror-paired prime queens on the 13 selected columns.

The labels -6,...,6 on each axis are ranks. Each row step is 30,030.
The column offsets can be irregular. Both diagonal tests use ranks mod 13.
An unordered pair of reflected paths is named by the path taking a positive
column at row +1. Test with and without requiring a half-turn about the center.
"""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import isqrt

STEP = 30_030
CENTER = 15_113_803
AXIS = range(-6, 7)
HALF = range(1, 7)
LIMIT = (STEP - 1) // 2
ORIGINAL = tuple(CENTER + STEP * row for row in AXIS)


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def columns():
    """Mark every proper multiple in a single interval spanning the 13 rows."""
    low = ORIGINAL[0] - LIMIT
    high = ORIGINAL[-1] + LIMIT
    assert low > isqrt(high)
    live = bytearray([1]) * (high - low + 1)
    for d in range(2, isqrt(high) + 1):
        start = (-low) % d
        live[start::d] = bytes((high - low - start) // d + 1)
    paired = {}
    for row in AXIS:
        if row:
            idx = CENTER + STEP * row - low
            paired[row] = {h for h in range(1, LIMIT + 1) if live[idx - h] and live[idx + h]}
    assert [row for row, widths in paired.items() if 6 in widths] == [-6, 4, 6]
    common = {(a, b): sorted(paired[a] & paired[b]) for a, b in combinations(paired, 2)}
    offsets = {h for widths in common.values() for h in widths}
    assert len(offsets) == 256 and min(offsets) == 6 and all(h % 6 == 0 for h in offsets)
    signed = {0, *offsets, *(-h for h in offsets)}
    primes = set()
    for x in signed:
        for p in ORIGINAL:
            n = p + x
            checked = prime(n)
            assert checked == live[n - low]
            if checked:
                primes.add(n)
    assert len(primes) == 2_539 and set(ORIGINAL) <= primes
    print("Trial division checked", len(signed) * 13, "distinct values, primes", len(primes))
    return common, primes


def extend(path, unused, plus, minus):
    """Assign rows 1,...,12 on the torus. Center (0,0) is supplied."""
    if not unused:
        # Return signed ranks in the display order -6,...,6.
        yield path[-6:] + path[:7]
        return
    r = len(path)
    for k in sorted(unused):
        if r == 1 and k < 0:
            continue
        up = (r + k) % 13
        down = (r - k) % 13
        if up not in plus and down not in minus:
            yield from extend(path + (k,), unused - {k}, plus | {up}, minus | {down})


def row_pairs(path):
    """Two rows use signs of each absolute rank, one per sign."""
    return tuple(tuple(r for r, k in zip(AXIS, path) if abs(k) == j) for j in HALF)


def queen_patterns():
    by_rows = defaultdict(list)
    for path in extend((0,), set(AXIS) - {0}, {0}, {0}):
        for positions in (path, tuple(-k for k in path)):
            assert sorted(positions) == list(AXIS)
            for direction in (-1, 1):
                diagonals = {(r + direction * k) % 13 for r, k in zip(AXIS, positions)}
                assert diagonals == set(range(13))
        by_rows[row_pairs(path)].append(path)
    assert len(by_rows) == 157 and sum(map(len, by_rows.values())) == 174
    return by_rows


def half_turn_patterns(by_rows):
    by_ranks = {}
    for rows, paths in by_rows.items():
        if all(a == -b for a, b in rows):
            ranks = tuple(map(abs, paths[0][7:]))
            assert ranks not in by_ranks
            by_ranks[ranks] = [p[7:] for p in paths]
    assert len(by_ranks) == 13 and sum(map(len, by_ranks.values())) == 18
    return by_ranks


def linear(path):
    return all((k - i * path[0]) % 13 == 0 for i, k in enumerate(path, 1))


def routes(widths, path):
    offsets = tuple(-h for h in reversed(widths)) + (0,) + widths
    first = [p + offsets[k + 6] for p, k in zip(ORIGINAL, path)]
    second = [p + offsets[6 - k] for p, k in zip(ORIGINAL, path)]
    return first, second


def powers(values):
    return sum(n * n for n in values), sum(n ** 3 for n in values)


REFERENCE = powers(ORIGINAL)


def verify_routes(widths, paths, primes):
    differences = []
    for path in paths:
        first, second = routes(widths, path)
        assert set(first) & set(second) == {CENTER}
        assert set(first) | set(second) <= primes
        assert sum(first) == sum(second) == 13 * CENTER
        assert all(a + b == 2 * p for p, a, b in zip(ORIGINAL, first, second))
        if all(a == -b for a, b in zip(path, reversed(path))):
            for values in (first, second):
                assert all(a + b == 2 * CENTER for a, b in zip(values, reversed(values)))
        a, b = powers(first)
        x, y = powers(second)
        square_gap = min(abs(a - REFERENCE[0]), abs(x - REFERENCE[0]))
        cube_gap = min(abs(b - REFERENCE[1]), abs(y - REFERENCE[1]))
        differences.append((abs(a - x), abs(b - y), square_gap, cube_gap, widths, path))
    return differences


def check_moments(differences):
    """Compare ordinary powers, then repartition the 24 noncentral values."""
    assert len(differences) == 23_868
    minima = []
    for i, label in enumerate(("between squares", "between cubes", "line squares", "line cubes")):
        low = min(item[i] for item in differences)
        best, = [item for item in differences if item[i] == low]
        minima.append(low)
        print("Unique minimum", label, low, best[-2], best[-1])
    assert minima == [0, 11_477_376_630_720, 32_328, 4_518_185_667_840]
    equal, = [item for item in differences if item[0] == 0]
    assert equal[1] == 909_859_392_842_400
    left, right = routes(*equal[-2:])
    left.remove(CENTER)
    right.remove(CENTER)
    assert set(left).isdisjoint(right)
    assert sum(left) == sum(right) == 181_365_636
    assert powers(left)[0] == powers(right)[0] == 2_741_289_246_450_084
    # Any new partition into two groups of 12 exchanges two subsets of equal
    # size, one from each group. Counting both orientations doubles every split.
    for degree in (1, 2):
        a = [x ** degree for x in left]
        b = [x ** degree for x in right]
        exchanges = []
        for k in range(13):
            counts = Counter(map(sum, combinations(a, k)))
            exchanges.append(sum(counts[sum(part)] for part in combinations(b, k)))
        assert sum(exchanges) == (564 if degree == 1 else 2)
        print("Power, labeled exchanges, unordered splits", degree, exchanges, sum(exchanges) // 2)


def grid_count(widths, primes):
    offsets = {0, *widths, *(-h for h in widths)}
    grid = {p + x for p in ORIGINAL for x in offsets}
    assert len(grid) == 169
    return len(grid & primes)


def leaders(label, counts, expected, boards):
    best = max(counts.values())
    winners = sorted(b for b in counts if counts[b] == best)
    assert best == expected and winners == boards
    print(label, "boards, maximum primes, winners", len(counts), best, winners)


def check_half_turn(common, primes, patterns):
    distances = [common[-i, i] for i in HALF]
    for i, options in enumerate(distances, 1):
        print("Absolute row, possible offsets", i, options)
    assert list(map(len, distances)) == [11, 5, 2, 11, 5, 7]
    assert distances[2] == [13_236, 14_346]
    # No width belongs to two opposite row pairs. Each such board fixes its assignment.
    assert len({h for options in distances for h in options}) == 41
    column_totals = {h: sum(p + x in primes for p in ORIGINAL for x in (-h, h))
                     for options in distances for h in options}
    counts = {}
    queens = {}
    used = Counter()
    multiplicity = Counter()
    for board in product(*distances):
        counts[board] = 13 + sum(column_totals[h] for h in board)
        ordered = sorted(board)
        ranks = tuple(ordered.index(h) + 1 for h in board)
        if ranks not in patterns:
            continue
        paths = patterns[ranks]
        used[ranks] += 1
        assert grid_count(board, primes) == counts[board]
        queens[board] = counts[board]
        multiplicity[len(paths), sum(map(linear, paths))] += 1
        if board[-1] == 6:
            assert ranks == (2, 4, 6, 5, 3, 1)
    for ranks, total in sorted(used.items()):
        print("Absolute ranks, boards, signed paths", ranks, total, patterns[ranks])
    assert len(counts) == 42_350 and len(queens) == 747
    assert len(used) == 6 and {h for board in queens for h in board} == set(column_totals)
    assert multiplicity == {(1, 0): 207, (2, 1): 540}
    print("Boards grouped by (unordered pairs, linear pairs)", dict(multiplicity))
    radius = min(map(max, counts))
    smallest = {b: n for b, n in queens.items() if max(b) == radius}
    corners = {b: n for b, n in queens.items() if b[-1] == 6}
    both = {b: n for b, n in smallest.items() if b in corners}
    assert radius == 13_236 and sum(max(b) == radius for b in counts) == 8_064
    assert (len(smallest), len(corners), len(both)) == (274, 160, 80)
    print("Minimum radius", radius, "all boards at minimum", 8_064)
    leaders("All", counts, 91, [(13824, 3756, 14346, 3660, 10854, 2436)])
    leaders("Queens", queens, 82, [(13824, 3756, 13236, 6384, 10854, 6576),
                                   (13824, 3756, 13236, 6384, 10986, 10980)])
    leaders("Queens at minimum radius", smallest, 79, [(2646, 6300, 13236, 6384, 4584, 2436)])
    leaders("Queens with original corners", corners, 78, [(2646, 6300, 14346, 6384, 4584, 6)])
    leaders("Both", both, 76, [(2646, 6300, 13236, 6384, 4584, 6)])
    return {tuple(sorted(b)) for b in queens}, {tuple(sorted(b)) for b in corners}


def increasing(options, prefix=()):
    """Enumerate the six selected widths in rank order."""
    if not options:
        yield prefix
        return
    for h in options[0]:
        if not prefix or h > prefix[-1]:
            yield from increasing(options[1:], prefix + (h,))


def corner_test(options):
    """Greedy widths minimize every component. Report where a rank cannot fit."""
    prefix = [6]
    for choices in options[1:]:
        smallest = next((h for h in choices if h > prefix[-1]), None)
        if smallest is None:
            print("Fails after", prefix, "maximum at next rank", max(choices))
            return
        prefix.append(smallest)
    print("Feasible from", prefix)


def check_relaxed(common, primes, by_rows, strict, corners):
    pairs = Counter()
    realized = 0
    half_turn = Counter()
    end_pairs = Counter()
    corner_patterns = 0
    differences = []
    for rows, paths in by_rows.items():
        options = [common[row_pair] for row_pair in rows]
        if rows[0] == (-6, 6):
            corner_patterns += len(paths)
            print("Corner row assignment, geometric pairs", rows, len(paths))
            corner_test(options)
        matched = False
        for widths in increasing(options):
            matched = True
            differences.extend(verify_routes(widths, paths, primes))
            pairs[widths] += len(paths)
            if all(a == -b for a, b in rows):
                half_turn[widths] += len(paths)
            if widths[0] == 6:
                end_pairs[rows[0]] += len(paths)
                assert (widths in corners) == (6 in rows[0])
        if matched:
            realized += len(paths)
    check_moments(differences)
    assert corner_patterns == 5 and realized == 112
    assert set(half_turn) == strict and sum(half_turn.values()) == 1_287
    assert len(pairs) == 21_454 and sum(pairs.values()) == 23_868
    assert Counter(pairs.values()) == {1: 19_040, 2: 2_414}
    assert end_pairs == {(-6, 4): 755, (-6, 6): 320}
    print("Geometric pairs, realized, boards, path-board pairs", 174, realized, len(pairs), sum(pairs.values()))
    print("Width 6, row pairs and placements", dict(end_pairs))
    totals = {h: sum(p + x in primes for p in ORIGINAL for x in (-h, h))
              for h in {h for widths in pairs for h in widths}}
    counts = {widths: 13 + sum(totals[h] for h in widths) for widths in pairs}
    smallest = min(widths[-1] for widths in pairs)
    tight = {w: n for w, n in counts.items() if w[-1] == smallest}
    assert tight == {(150, 654, 834, 1254, 1344, 1824): 71,
                     (150, 654, 834, 1326, 1344, 1824): 70,
                     (564, 654, 834, 1254, 1344, 1824): 73,
                     (564, 654, 834, 1326, 1344, 1824): 72}
    path = (-3, 3, 6, 4, -4, -2, 0, 2, -6, 5, -5, 1, -1)
    assert path in by_rows[row_pairs(path)]
    for w in tight:
        assert pairs[w] == 1 and grid_count(w, primes) == tight[w]
        verify_routes(w, [path], primes)
    print("Minimum boards in increasing order, primes", sorted(tight.items()))
    print("Shared path in row order", path)
    six = {w: n for w, n in counts.items() if w[0] == 6}
    assert len(six) == 805 and min(w[-1] for w in six) == 5100
    assert [w for w in sorted(six) if w[-1] == 5100] == [
        (6, 330, 1494, 2436, 3384, 5100), (6, 330, 1494, 2436, 3756, 5100)]
    assert sum(pairs[w] for w in corners) == 320
    assert sum(pairs[w] for w in corners if w[-1] == 13_236) == 160
    leaders("Relaxed", counts, 93, [(3660, 5520, 7770, 10854, 12774, 13824)])
    leaders("Relaxed with width 6", six, 89, [(6, 3660, 3756, 5100, 7284, 10854)])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    common, primes = columns()
    by_rows = queen_patterns()
    strict, corners = check_half_turn(common, primes, half_turn_patterns(by_rows))
    check_relaxed(common, primes, by_rows, strict, corners)
