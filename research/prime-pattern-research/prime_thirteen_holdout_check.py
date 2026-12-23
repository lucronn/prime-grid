"""Replay the 94 saved lines and compute the exact stratified permutation tail."""

import csv
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, permutations
from math import comb, factorial, gcd, isqrt, prod
from pathlib import Path
from random import Random


def prime(n):
    # The first seven prime bases suffice below the stated strict cutoff.
    assert 17 < n < 341_550_071_728_321
    if n % 2 == 0:
        return False
    odd = n - 1
    while odd % 2 == 0:
        odd //= 2
    for a in (2, 3, 5, 7, 11, 13, 17):
        x = pow(a, odd, n)
        if x == 1:
            continue
        e = odd
        while x != n - 1:
            e *= 2
            if e >= n - 1:
                return False
            x = x * x % n
    return True


def subsamples(capacity, size):
    """Counts drawn for one tied rank and their number of label orders."""
    if size == 0:
        yield (0,) * len(capacity), 1
        return
    if not capacity or size > sum(capacity):
        return
    for n in range(min(capacity[0], size) + 1):
        for tail, weight in subsamples(capacity[1:], size - n):
            yield (n,) + tail, comb(size, n) * weight


def law(group):
    """Distribute a fixed multiset of outcomes into successive tied ranks."""
    ranks, values = zip(*group)
    frequency = Counter(values)
    total = tuple(frequency[x] for x in sorted(frequency))
    states = {(0,) * len(total): Counter({0: 1})}
    for rank, size in sorted(Counter(ranks).items()):
        next_states = defaultdict(Counter)
        for used, masses in states.items():
            remaining = tuple(n - j for n, j in zip(total, used))
            # A new label beats lower earlier labels and loses to higher ones.
            delta = [sum(used[:i]) - sum(used[i+1:]) for i in range(len(total))]
            for added, weight in subsamples(remaining, size):
                shift = sum(n * d for n, d in zip(added, delta))
                target = next_states[tuple(a + b for a, b in zip(used, added))]
                for score, count in masses.items():
                    target[score + shift] += count * weight
        states = next_states
    result = states[total]
    assert sum(result.values()) * prod(map(factorial, total)) == factorial(len(group))
    assert sum(score * count for score, count in result.items()) == 0
    return result


def score(group):
    ordered = sorted(group)
    return sum((y > x) - (y < x) for (a, x), (b, y) in combinations(ordered, 2) if b > a)


def brute(group):
    ranks, labels = zip(*group)
    return Counter(score(zip(ranks, order)) for order in set(permutations(labels)))


def exact(groups):
    pooled = Counter({0: 1})
    observed = 0
    for key, group in sorted(groups.items()):
        distribution = law(group)
        if len(group) <= 7:
            assert distribution == brute(group)
        observed += score(group)
        combined = Counter()
        for subtotal, a in pooled.items():
            for value, b in distribution.items():
                combined[subtotal + value] += a * b
        pooled = combined
        print("Stratum", key, "squares", len(group), "sum", score(group))
    tail = sum(n for value, n in pooled.items() if value >= observed)
    p = Fraction(tail, sum(pooled.values()))
    print("Pooled sum", observed, "tail", tail, "of", sum(pooled.values()), p, float(p))


def panel(k, pairs, groups):
    small = [p for p in range(2, 720) if all(p % j for j in range(2, isqrt(p)+1))]
    width = prod(p for p in small if p <= 23)
    low = 2**k + (-2**k % width)
    high = low + 300_000 * width
    rng = Random(130_000 + k)
    cols = set()
    while len(cols) < 64:
        c = rng.randint(7, width - 7)
        if gcd(width, c) == 1 and all(abs(c - r) >= 13 for r in cols):
            cols.add(c)
    lines = {(a, d) for a, d in pairs if 2**k <= a < 2**(k+1)}
    chosen = {min((a, d) for a, d in lines if a % width == c)
              for c in {a % width for a, d in lines}}
    records = {}
    for a, d in sorted(lines):
        assert a % width in cols and d > 0 and d % width == 0
        assert low <= a - 6 < a + 12*d + 6 < high
        line = range(a, a + 13*d, d)
        assert all(map(prime, line))
        neighbors = {p + x for p in line for x in (-6, -4, -2, 2, 4, 6)}
        through23 = {n for n in neighbors if gcd(width, n) == 1}
        through719 = {n for n in through23 if all(n % p for p in small if p > 23)}
        hits = {n for n in neighbors if prime(n)}
        assert hits <= through719
        if (a, d) in chosen:
            records[a, d] = len(through23), len(through719), len(hits)
            groups[k, len(through23)].append((len(through719), len(hits)))
    print("Band", k, "windows", len(lines), "columns", len(chosen),
          "total", tuple(map(sum, zip(*records.values()))))
    for field in (0, 1):
        select = sorted(chosen, key=lambda t: (-records[t][field], t))[:(len(chosen)+3)//4]
        print("Quarter", (23, 719)[field], tuple(map(sum, zip(*(records[t] for t in select)))))


def main():
    with Path(__file__).with_name("prime_thirteen_holdout.csv").open() as stream:
        pairs = [(int(row["first"]), int(row["step"])) for row in csv.DictReader(stream)]
    assert len(pairs) == len(set(pairs)) == 94
    assert all(2**46 <= a < 2**48 for a, d in pairs)
    groups = defaultdict(list)
    for k in (46, 47):
        panel(k, pairs, groups)
    exact(groups)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    main()
