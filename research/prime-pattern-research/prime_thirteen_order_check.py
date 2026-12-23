"""Independent replay of the row-order experiment, using only the standard library."""

from collections import Counter
from functools import cache
from itertools import combinations
from math import factorial, isqrt, prod


def original_rows():
    def is_prime(n):
        return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))

    return tuple(
        sum(1 << j for j in range(13) if is_prime(14_933_617 + 30_030 * i + j))
        for i in range(13)
    )


def spectrum(rows):
    """Count separations column by column, independently of the path recurrence."""
    counts = [0] * len(rows)
    for j in range(13):
        occupied = [i for i, mask in enumerate(rows) if mask & (1 << j)]
        for a, b in combinations(occupied, 2):
            counts[b - a] += 1
    return counts


def multiplicity(rows):
    return prod(factorial(n) for n in Counter(rows).values())


def adjacent_distribution(rows):
    # Temporarily distinguish copies of identical rows. Pack the coefficients
    # of the path generating polynomial in base 2**width. At each degree we
    # have at most 13! labeled paths, so coefficients never carry.
    n = len(rows)
    width = factorial(n).bit_length()
    shifts = [[width * (a & b).bit_count() for b in rows] for a in rows]

    @cache
    def paths(subset, last):
        remaining = subset ^ (1 << last)
        if not remaining:
            return 1
        polynomial = 0
        choices = remaining
        while choices:
            bit = choices & -choices
            previous = bit.bit_length() - 1
            polynomial += paths(remaining, previous) << shifts[previous][last]
            choices ^= bit
        return polynomial

    packed = sum(paths((1 << n) - 1, last) for last in range(n))
    paths.cache_clear()
    copies = multiplicity(rows)
    histogram = {}
    degree = 0
    while packed:
        packed, coefficient = divmod(packed, 1 << width)
        if coefficient:
            assert coefficient % copies == 0
            histogram[degree] = coefficient // copies
        degree += 1
    assert sum(histogram.values()) * copies == factorial(n)
    return histogram


def restore(rows, target):
    """Fix the two ends first. Count all unfilled interiors by multinomials."""
    n = len(rows)
    assert n % 2 == 1
    counts = Counter(rows)
    masks = tuple(counts)
    matches = [0] * n
    solutions = []

    def outside_in(left, right):
        # Both partial sequences run from their respective end inward.
        depth = len(left)
        lag = n - 1 - depth
        if depth == n // 2:
            middle, = counts.elements()
            order = left + (middle,) + right[::-1]
            observed = spectrum(order)
            assert observed[lag + 1:] == target[lag + 1:]
            for distance in range(lag, 0, -1):
                if observed[distance] != target[distance]:
                    return
                matches[distance] += 1
            solutions.append(order)
            return

        # Only pairs touching the newly assigned rows remain unknown at
        # this lag. At depth zero these two pairs are the same pair.
        need = target[lag] - sum(
            (left[i] & right[depth - i]).bit_count() for i in range(1, depth)
        )
        for a in masks:
            if not counts[a]:
                continue
            counts[a] -= 1
            other = need - (a & right[0]).bit_count() if depth else need
            anchor = left[0] if depth else a
            for b in masks:
                if not counts[b] or (anchor & b).bit_count() != other:
                    continue
                counts[b] -= 1
                remaining = n - 2 * (depth + 1)
                copies = prod(factorial(c) for c in counts.values())
                matches[lag] += factorial(remaining) // copies
                outside_in(left + (a,), right + (b,))
                counts[b] += 1
            counts[a] += 1

    outside_in((), ())
    assert matches[1] == len(set(solutions)) == len(solutions)
    assert rows in solutions and rows[::-1] in solutions
    assert all(Counter(order) == Counter(rows) for order in solutions)
    return matches, solutions


def main():
    rows = original_rows()
    assert sum(mask.bit_count() for mask in rows) == 35
    for distance, expected in [(2, 7), (6, 13)]:
        assert sum((m & (m >> distance)).bit_count() for m in rows) == expected
    target = spectrum(rows)
    assert target[1] == 19
    print("Vertical counts by increasing lag", target[1:])
    histogram = adjacent_distribution(rows)
    total = sum(histogram.values())
    # Each unordered pair of labeled rows is adjacent in 2/n of the orders.
    moment = sum(score * count for score, count in histogram.items())
    assert moment * len(rows) == 2 * total * sum(target)
    print("Distinct orders", total, "adjacent frequencies", histogram)
    matches, solutions = restore(rows, target)
    print("Orders matching lags 12 down to k", {k: matches[k] for k in range(12, 0, -1)})
    print("All lags", len(solutions), "rivals excluding reversal", len(solutions) - 2)
    print("Row types use the first occurrence of each mask, numbered from 1")
    labels = {rows: "Original", rows[::-1]: "Reversal"}
    for order in solutions:
        print(labels.get(order, "Rival"), *(rows.index(mask) + 1 for mask in order))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    main()
