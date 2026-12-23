"""Compare the two complete exchange lists and reproduce the subset and spacing counts."""

from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
from math import comb
from pathlib import Path
from sys import argv

from prime_thirteen_minimum_check import LINE, ROWS, moments, valid


def records(file):
    entries = set()
    for line in Path(file).read_text().splitlines():
        data = tuple(map(int, line.split()))
        n = len(data)//2
        assert 4 <= n <= 7
        removed, inserted = data[:n], data[n:]
        assert tuple(sorted(removed)) == removed and tuple(sorted(inserted)) == inserted
        assert (removed, inserted) not in entries and valid(removed, inserted)
        entries.add((removed, inserted))
    return entries


def powers(values, degree):
    return tuple(sum(x**k for x in values) for k in range(1, degree+1))


def subsets(length):
    """All unordered pairs of subsets with common size and three equal totals."""
    classes = defaultdict(list)
    for n in range(length+1):
        for rows in combinations(range(1, length+1), n):
            classes[n, moments(rows)].append(frozenset(rows))
    reduced = Counter()
    for group in classes.values():
        for a, b in combinations(group, 2):
            reduced[tuple(sorted(a-b)), tuple(sorted(b-a))] += 1
    print("Length, class sizes, disjoint identities", length,
          dict(Counter(map(len, classes.values()))), len(reduced))
    return reduced


def quartets():
    assert not subsets(11)
    first = (1, 5, 8, 12), (2, 3, 10, 11)
    second = tuple(tuple(r+1 for r in side) for side in first)
    assert subsets(12) == {first: 16}
    assert subsets(13) == {first: 32, second: 32}
    more = subsets(14)
    assert Counter(len(a) for a, b in more) == {4: 4, 6: 2}
    assert ((1, 7, 8, 14), (2, 4, 11, 13)) in more
    used = {x for pair in (first, second) for side in pair for x in side}
    assert set(ROWS)-used == {7}
    # Check the bounded class totals in the polynomial proof directly.
    for p in (2, 3, 5):
        amounts = [len(range(i, 13, p)) for i in range(p)]
        print("Class capacities", p, amounts)
    bounds = [sum((x-6)**2 for x in range(i, 13, 5)) for i in range(5)]
    assert bounds == [53, 50, 53, 13, 13] and min(bounds[:3])*2 > sum(bounds[3:])+max(bounds[:3])
    return {first, second}


def digits():
    classes = defaultdict(list)
    sums = []
    for size in range(14):
        for rows in combinations(ROWS, size):
            exact = powers([LINE[r-1] for r in rows], 4)
            sums.append((rows, exact))
            classes[exact[:3]].append(rows)
    assert len(sums) == 8192 and len(classes) == 8128
    assert len({s[3] for _, s in sums}) == 8192
    assert len({s[:2] for _, s in sums}) == 5364
    assert moments((1, 5, 6))[:2] == moments((2, 3, 7))[:2]
    assert moments((1, 5, 6))[2] != moments((2, 3, 7))[2]
    for m in (10**5, 10**6, 2**18, 2**19, 23035, 91653):
        buckets = defaultdict(list)
        for rows, s in sums:
            buckets[s[2] % m].append((rows, s))
        conflict = sum(len({7 in rows for rows, _ in group}) > 1 for group in buckets.values())
        sufficient = all(len({s[:3] for _, s in group}) == 1 for group in buckets.values())
        print("Modulus, endings, center conflicts, frequencies", m, len(buckets), conflict,
              dict(Counter(map(len, buckets.values()))))
        assert (conflict == 0) == (m in (10**6, 2**19, 23035, 91653))
        assert sufficient == (m in (10**6, 2**19, 91653))
        if m == 10**5:
            assert conflict == 408
            assert {rows for rows, _ in buckets[68338]} == {(2, 3, 7, 9), (1, 4, 5, 11)}
        if m == 10**6:
            assert Counter(map(len, buckets.values())) == {1: 8064, 2: 64}
            for residue in (653488, 396728, 268338, 468338):
                print(residue, [(r,s[2]) for r,s in buckets[residue]])


def displacement(before, after):
    return max(abs(x-y) for x,y in zip(before, after, strict=True))


def exchanges(first, second, identities):
    hits = records(first)
    assert hits == records(second)
    assert Counter(len(r) for r, _ in hits) == {6: 13, 7: 23}
    print("Ordered record digest", sha256(Path(second).read_bytes()).hexdigest())
    by_inserts = defaultdict(list)
    for removed, inserted in hits:
        by_inserts[inserted].append(set(removed))
        assert powers(inserted, 4)[3] != powers([LINE[i-1] for i in removed], 4)[3]
    duplicates = [sorted((tuple(sorted(a-b)), tuple(sorted(b-a))))
                  for values in by_inserts.values() for a,b in combinations(values, 2)]
    assert len(duplicates) == 2 and set(map(tuple, duplicates)) == identities
    assert len({r for r, _ in hits}) == len(hits)
    for n in (6, 7):
        group = sorted((r,z) for r,z in hits if len(r) == n)
        comparisons = []
        for removed, inserted in group:
            original = tuple(LINE[i-1] for i in removed)
            altered = sorted(set(LINE).difference(original).union(inserted))
            mirrored = len({x+y for side in (original, inserted)
                            for x,y in zip(side, reversed(side))}) == 1
            inside = LINE[0] < inserted[0] and inserted[-1] < LINE[-1]
            move = displacement(original, inserted)
            full = displacement(LINE, altered)
            assert (move < 15015) == (full < 15015)
            comparisons.append((move, removed, inserted, full, mirrored, inside))
        print("Replacements, mirrored, inside", n, Counter(x[-2:] for x in comparisons))
        best = min(comparisons)
        print("Nearest", best)
        assert best[0] == min(x[3] for x in comparisons) == {6: 15750, 7: 10290}[n]
        assert sum(x[0] == best[0] for x in comparisons) == 1
        assert not set.intersection(*(set(z) for _,z in group))
        near = [set(r) for delta,r,*_ in comparisons if delta < 15015]
        if n == 6:
            assert not near and sum(x[-2] for x in comparisons) == 9
        else:
            assert len(near) == 3 and set.intersection(*near) == {1,5,7}
            assert set(ROWS)-set.union(*near) == {10,13}
            print("Same row", [x[:3] for x in sorted(comparisons)[:3]])
    for k, expected in [(6, (1608,102,6)), (7, (1703,13,0)), (8, (1287,0,0))]:
        histogram = Counter()
        for kept in combinations(ROWS, k):
            count = sum(set(kept).isdisjoint(removed) for removed,_ in hits)
            histogram[count] += 1
        assert tuple(histogram[i] for i in range(3)) == expected and sum(expected) == comb(13,k)
        print(k, "pins", dict(histogram))


def local_obstruction():
    # At eight changes the proof at seven stops working.
    profiles = [t for t in combinations_with_replacement(range(6), 8)
                if all(x % 7 == 0 for x in moments(t)) and len(set(t)-{0}) > 1]
    assert profiles == [(2, 2, 2, 3, 4, 5, 5, 5)]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all arithmetic checks")
    local_obstruction()
    identities = quartets()
    digits()
    exchanges(argv[1], argv[2], identities)
