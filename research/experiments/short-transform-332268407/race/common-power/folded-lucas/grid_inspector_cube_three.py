"""All four norm counts from the multiplicities of ordinary pair products."""

import resource
from collections import Counter
from itertools import combinations_with_replacement
from math import prod
from statistics import median
from time import process_time

from grid_inspector_cube_four import MODULI, ordinary_points, power_counts, profile


def multiply(left, right, target, real):
    """Use the same unit representatives as the full norm-set calculation."""
    a, b = left
    c, d = right
    y = a * d + b * c
    if not real:
        return a * c - b * d, y
    x = a * c + 2 * b * d
    if 2 * y * y > target:
        sign = 1 if y > 0 else -1
        x, y = 3 * x - 4 * sign * y, 3 * y - 2 * sign * x
    return x, y


def pair_frequencies(points, target, real):
    counts = {}
    for left, right in combinations_with_replacement(points, 2):
        z = multiply(left, right, target, real)
        counts[z] = counts.get(z, 0) + (1 if left == right else 2)
    return counts


def midpoint_counts(points, target, real, frequencies):
    """Find the most central ordered decompositions of each product."""
    maxima = {}
    for left, right in combinations_with_replacement(points, 2):
        z = multiply(left, right, target, real)
        reflected = right[0], -right[1]
        score = frequencies[multiply(left, reflected, target, real)]
        ways = 1 if left == right else 2
        best, count = maxima.get(z, (0, 0))
        if score > best:
            maxima[z] = (score, ways)
        elif score == best:
            maxima[z] = (best, count + ways)
    powers = Counter()
    for _, count in maxima.values():
        h = count.bit_length() - 1
        assert count == 1 << h
        powers[h] += 1
    return tuple(
        sum(c * pow(k - 1, h, mod) for h, c in powers.items()) % mod
        for k, mod in enumerate(MODULI, 1)
    )


def lengths(histogram):
    """Undo the multiplicity convolution from the largest indices down."""
    while len(histogram) > 1:
        top = max(histogram)
        second = max(d for d in histogram if d != top)
        side, rem = divmod(top, top - second)
        assert not rem and side >= 2 and top % side == 0
        yield side
        reduced = {}
        for q in range(top // side, 0, -1):
            count = histogram.get(q * side, 0)
            if count:
                reduced[q] = count
                for index in range(q, q * side, q):
                    histogram[index] -= 2 * count
                histogram[q * side] -= count
        assert not any(histogram.values())
        histogram = reduced
    assert histogram == {1: 1}


def histogram_counts(frequencies):
    totals = [1] * len(MODULI)
    for side in lengths(Counter(frequencies.values())):
        for k, mod in enumerate(MODULI, 1):
            totals[k - 1] = totals[k - 1] * (1 + k * (side - 1)) % mod
    return tuple(totals)


def paired(n, real, midpoints=False):
    points = ordinary_points(n, real)
    frequencies = pair_frequencies(points, n * n, real)
    if midpoints:
        return midpoint_counts(points, n * n, real, frequencies)
    return histogram_counts(frequencies)


def histogram_audit():
    cases = 0
    for dimension in range(1, 6):
        for sides in combinations_with_replacement(range(2, 8), dimension):
            hist = Counter({1: 1})
            for m in sides:
                grown = Counter()
                for q, c in hist.items():
                    for t in range(1, 2 * m):
                        grown[q * min(t, 2 * m - t)] += c
                hist = grown
            assert sum(t * v for t, v in hist.items()) == prod(sides) ** 2
            assert hist[2] % 2 == (sides == (2,))
            assert tuple(lengths(hist)) == tuple(reversed(sides))
            cases += 1
    print("Histogram cases", cases)


def point_audit():
    for real, primes in ((False, (5, 13, 17)), (True, (7, 17, 23))):
        for exponents in ((1,), (2,), (4,), (1, 1, 1), (3, 2), (2, 2, 1)):
            n = prod(p**e for p, e in zip(primes, exponents))
            pts = ordinary_points(n, real)
            counts = pair_frequencies(pts, n * n, real)
            assert sum(counts.values()) == len(pts) ** 2
            assert Counter(counts.values())[2] % 2 == (exponents == (1,))
            assert sorted(lengths(Counter(counts.values()))) == sorted(
                e + 1 for e in exponents
            )
            assert (
                histogram_counts(counts)
                == midpoint_counts(pts, n * n, real, counts)
                == profile(exponents)
            )
    cases = 0
    for real, labels in (
        (False, [1 + (8 * t) ** 4 for t in range(1, 25)]),
        (False, [1 + 16 * t * t for t in range(1, 129)]),
        (True, [2**t - 1 for t in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31)]),
    ):
        for n in labels:
            assert paired(n, real) == paired(n, real, True) == power_counts(n, real)
            cases += 1
    print("Known profiles and direct norm-set comparisons", 12, cases)


def bench(primes, real):
    n = prod(primes)
    want = profile([1] * len(primes))
    times = [[], [], [], []]
    for _ in range(3):
        for i, method in enumerate(
            (
                lambda: len(ordinary_points(n, real)),
                lambda: paired(n, real),
                lambda: paired(n, real, True),
                lambda: power_counts(n, real),
            )
        ):
            start = process_time()
            answer = method()
            times[i].append(process_time() - start)
            assert answer == (want[0] if i == 0 else want)
    print(
        "N, real, counts, median milliseconds",
        n,
        real,
        want,
        [round(1000 * median(t), 4) for t in times],
    )


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (5, 6))
    histogram_audit()
    point_audit()
    bench((5, 13, 17, 29, 37, 41), False)
    bench((7, 17, 23, 31, 41, 47), True)
