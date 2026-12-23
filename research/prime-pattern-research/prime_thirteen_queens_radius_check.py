"""Verify the least radius giving reflected prime queens equal through cubes.

No assumption about the ordering of the actual integers in adjacent rows.
The row and selected-column ranks are the coordinates used for the torus.
"""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations
from math import isqrt

from prime_thirteen_queens_check import (
    AXIS, CENTER, HALF, ORIGINAL, STEP, prime, queen_patterns, routes,
)

BOUND = 90_089
LOW = ORIGINAL[0] - BOUND
HIGH = ORIGINAL[-1] + BOUND


def sieve():
    assert LOW > isqrt(HIGH)
    live = bytearray([1]) * (HIGH - LOW + 1)
    for d in range(2, isqrt(HIGH) + 1):
        first = (-LOW) % d
        live[first::d] = bytes((HIGH - LOW - first) // d + 1)
    by_row = {}
    for i in AXIS:
        if i:
            index = CENTER + i * STEP - LOW
            by_row[i] = {h for h in range(1, BOUND + 1) if live[index + h] and live[index - h]}
    options = {(i, j): sorted(by_row[i] & by_row[j]) for i, j in combinations(by_row, 2)}
    return live, options


def triples(options):
    for h, a, b in options[0]:
        for k, c, d in options[1]:
            if h < k:
                for m, e, f in options[2]:
                    if k < m:
                        yield a + c + e, b + d + f, (h, k, m)


def matches(path, rows, choices):
    """A signed offset x_i contributes i*x_i and i²*x_i to the two tests.

    All widths appear once with each sign. Thus sums of x_i and x_i³
    vanish and the two tests are equivalent to equality through cubes.
    """
    options = []
    for j, row_pair in zip(HALF, rows):
        pos = path.index(j) - 6
        neg = path.index(-j) - 6
        assert tuple(sorted((pos, neg))) == row_pair
        options.append([(h, (pos - neg) * h, (pos**2 - neg**2) * h) for h in choices[row_pair]])
    left = defaultdict(list)
    for a, b, lower in triples(options[:3]):
        left[a, b].append(lower)
    for a, b, upper in triples(options[3:]):
        for lower in left.get((-a, -b), ()):
            if lower[-1] < upper[0]:
                yield lower + upper


@cache
def trial(n):
    return prime(n)


def verify(widths, path, live):
    left, right = routes(widths, path)
    values = set(left + right + list(ORIGINAL))
    assert all(trial(n) for n in values)
    for power in range(1, 4):
        assert sum(n**power for n in left) == sum(n**power for n in right)
    assert sum(n**4 for n in left) != sum(n**4 for n in right)
    offsets = (0,) + widths + tuple(-w for w in widths)
    grid = {p + h for p in ORIGINAL for h in offsets}
    assert values <= grid
    assert all(trial(n) == live[n - LOW] for n in grid)
    return len(values), len(grid), sum(map(trial, grid))


def partition(widths, path):
    left, right = routes(widths, path)
    left.remove(CENTER)
    right.remove(CENTER)
    assert len(set(left + right)) == 24
    for degree, count in enumerate((636, 1, 1), 1):
        a = [n**degree for n in left]
        b = [n**degree for n in right]
        # A balanced repartition swaps two equal-sized, equal-total subsets.
        # Every unordered split corresponds to two complementary exchanges.
        exchanges = 0
        for size in range(13):
            sums = Counter(map(sum, combinations(a, size)))
            exchanges += sum(sums[sum(part)] for part in combinations(b, size))
        assert exchanges == 2 * count
        print("After dropping center, degree, common sum, splits", degree, sum(a), count)


def earliest(label, boards, expected):
    radius = min(widths[-1] for widths, path in boards)
    winner, = [(widths, path) for widths, path in boards if widths[-1] == radius]
    assert (radius, boards[winner]) == expected
    widths, path = winner
    print(label, "pairs, first widths, path, prime cells", len(boards), widths, path, boards[winner])
    return winner


def check():
    live, choices = sieve()
    geometry = queen_patterns()
    assert sum(map(len, geometry.values())) == 174
    counts = Counter()
    clean = {}
    distinct = {}
    for rows, paths in geometry.items():
        for path in paths:
            for widths in matches(path, rows, choices):
                seen, cells, primes = verify(widths, path, live)
                symmetric = all(a == -b for a, b in zip(path, reversed(path)))
                counts[symmetric, seen == 37, cells == 169] += 1
                if seen == 37:
                    clean[widths, path] = primes
                if cells == 169:
                    distinct[widths, path] = primes
    # No half-turn condition was imposed in the search.
    assert counts == {(True, False, False): 154, (True, True, False): 4, (True, True, True): 534}
    assert len(clean) == 538 and len(distinct) == 534
    assert len({widths for widths, path in distinct}) == 534
    assert sorted(w[-1] for w, path in clean if w[-1] <= STEP) == [20436, 24984, 29730]
    print("Limit, formal matches by (half-turn, 37 distinct, 169 distinct)", BOUND, counts)
    first = earliest("37 distinct", clean, (20436, 69))
    assert first == earliest("169 distinct", distinct, (20436, 69))
    lines = {(w, s): n for (w, s), n in distinct.items()
             if all((s[7] * i - k) % 13 == 0 for i, k in zip(AXIS, s))}
    corners = {(w, s): n for (w, s), n in distinct.items()
               if w[0] == 6 and abs(s[0]) == abs(s[-1]) == 1}
    assert len(lines) == 209 and len(corners) == 30
    earliest("Linear, 169 distinct", lines, (24984, 77))
    earliest("Original corners, 169 distinct", corners, (46470, 79))
    print("Board values checked separately by trial division", trial.cache_info().currsize)
    partition(*first)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check()
