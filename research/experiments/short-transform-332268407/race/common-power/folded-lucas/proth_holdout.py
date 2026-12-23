"""Exact two-fold prediction and a symmetry-preserving null for proth_fold."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import comb, isqrt

from proth_fold import DIVISORS, best_alignment, inversions, prefix
from proth_walk import reference


@lru_cache(maxsize=64)
def binomial_counts(n):
    """Number of ways to get at most i heads in n flips, for i = 0..n."""
    counts = [1]
    term = 1
    for i in range(n):
        term = term * (n - i) // (i + 1)
        counts.append(counts[-1] + term)
    return counts


@lru_cache(maxsize=4096)
def expected_sign(offset, singles, doubles):
    """Mean sign of offset plus fair signed weights 1 and 2. A tie scores 0."""
    counts = binomial_counts(singles)

    def at_most(i):
        if i < 0:
            return 0
        return counts[min(i, singles)]

    total = 0
    for y in range(doubles + 1):
        # With x positive singles and y positive doubles, the sum is 2*x - pivot.
        pivot = singles + 2 * doubles - offset - 4 * y
        positive = counts[-1] - at_most(pivot // 2)
        negative = at_most((pivot - 1) // 2)
        total += comb(doubles, y) * (positive - negative)
    return Fraction(total, 1 << (singles + doubles))


def address(p, z, side):
    """Choose the member of {z, -z} where the p/12 bit vanishes."""
    inv = inversions(z, p)
    assert inv & 1 == side
    bits = sum(prefix(p // d, 2 * z, p) << i for i, d in enumerate(DIVISORS))
    tag = (inv >> 1) & 3
    if bits & 8:
        bits ^= 8
        tag = (-tag - side) % 4
    return bits + 64 * tag


def orbit_tables(p):
    assert p % 96 == 65 and all(p % d for d in range(2, isqrt(p) + 1))
    assert DIVISORS == (4, 6, 8, 12, 16, 24)
    tables = {(width, side): defaultdict(Counter) for width in (6, 8) for side in (0, 1)}
    sizes = Counter()
    for z in range(1, (p + 1) // 2):
        inverse = pow(z, -1, p)
        other = min(inverse, p - inverse)
        if z > other:
            continue
        side = prefix(p // 2, 2 * z, p)
        members = (z,) if z == other else (z, other)
        sizes[side] += len(members)
        labels = [reference(p, 1, r) for r in members]
        assert labels[-1] == (-1) ** side * labels[0]
        keys = [address(p, r, side) for r in members]
        for width in (6, 8):
            votes = Counter()
            for key, label in zip(keys, labels):
                votes[key % (1 << width)] += label
            for key, weight in votes.items():
                tables[width, side][key][weight] += 1
    assert sizes[0] == sizes[1] == (p - 1) // 4
    return tables


def scores(table, size):
    """Return true and null in-sample optima, then true held-out accuracy."""
    oracle = null = held = 0
    for counts in table.values():
        bias = sum(weight * count for weight, count in counts.items())
        oracle += abs(bias)
        singles = counts[1] + counts[-1]
        doubles = counts[2] + counts[-2]
        for weight, count in counts.items():
            if weight == 0:
                continue
            magnitude = abs(weight)
            a = singles - (magnitude == 1)
            b = doubles - (magnitude == 2)
            held += weight * count * expected_sign(bias - weight, a, b)
            null += magnitude * count * expected_sign(magnitude, a, b)
    return tuple(Fraction(size + excess, 2 * size) for excess in (oracle, null, held))


def check():
    for a in range(7):
        for b in range(7 - a):
            sums = [sum(row[:a]) + 2 * sum(row[a:]) for row in product((-1, 1), repeat=a + b)]
            for h in range(-13, 14):
                total = sum((x + h > 0) - (x + h < 0) for x in sums)
                assert expected_sign(h, a, b) == Fraction(total, len(sums))

    # Include an orbit with opposite labels in the same bin, giving 0 net votes.
    weights = (1, 1, -1, 2, -2, 0)
    size = sum(abs(w) for w in weights) + 2
    oracle, null, held = scores({0: Counter(weights)}, size)
    direct_null = direct_held = 0
    for flips in product((-1, 1), repeat=len(weights)):
        direct_null += abs(sum(w * s for w, s in zip(weights, flips)))
        for fold in (-1, 1):
            train = sum(w for w, s in zip(weights, flips) if s == fold)
            test = sum(weights) - train
            direct_held += test * ((train > 0) - (train < 0))
    assert (2 * oracle - 1) * size == abs(sum(weights))
    assert (2 * null - 1) * size * 2 ** len(weights) == direct_null
    assert (2 * held - 1) * size * 2 ** len(weights) == direct_held


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    check()
    print("p bits side bins oracle_pct null_oracle_pct held_pct")
    for p in (45569, 80897, 120833, 176129):
        tables = orbit_tables(p)
        if p == 45569:
            half, raw_scores = best_alignment(p)
        for (width, side), table in tables.items():
            row = scores(table, (p - 1) // 4)
            if p == 45569:
                assert row[0] * half == raw_scores[(width - 6) // 2][side]
            print(p, width, side, len(table), *(f"{100 * float(s):.5f}" for s in row))
