"""Exact finite controls for local two-key rankings after deleting competitors."""

from collections import Counter
from itertools import combinations, permutations, product
from math import comb, prod


def incidence(rows):
    """A cross-pair belongs to neither of its own keys."""
    assert len({prod(left)*prod(right) for left, right in rows}) == len(rows)
    pivots, internal = [], []
    for left, right in rows:
        a, b = set(left), set(right)
        pair = frozenset((min(a-b), min(b-a)))
        edges = {frozenset(edge) for key in (a, b) for edge in combinations(key, 2)}
        assert len(a) <= 5 and len(b) <= 5 and pair not in edges
        pivots.append(pair)
        internal.append(edges)
    dirty = [{j for j, edges in enumerate(internal) if pair in edges} for pair in pivots]
    return pivots, internal, dirty


def color(promoted, t, pivots, internal, dirty):
    groups = []
    for i in promoted:
        for group in groups:
            if all(j in dirty[i] for j in group):
                group.append(i)
                break
        else:
            groups.append([i])
    assert len(groups) <= t
    for first, *rest in groups:
        pairs = {pivots[i] for i in rest}
        assert len(pairs) == len(rest) and pairs <= internal[first]
    factor = 1+max(map(len, internal))
    assert len(promoted) <= factor*t <= 21*t


def check(rows, orders):
    n = len(rows)
    pivots, internal, dirty = incidence(rows)
    degrees = list(map(len, dirty))
    total, peak = sum(degrees), max(degrees)
    c = min(z+sum(d > z for d in degrees) for z in range(peak+1))
    stats = Counter()
    clean = []
    for r in range(1, n+1):
        for members in combinations(range(n), r):
            deleted = set().union(*(dirty[i] for i in members))
            if deleted.intersection(members):
                stats["internal conflict"] += 1
                continue
            clean.append((members, deleted))

    for order in orders:
        stats["orders"] += 1
        rank = {i: j for j, i in enumerate(order, 1)}
        reduced = []
        for members, deleted in clean:
            remaining = [i for i in order if i not in deleted]
            last = max(members, key=rank.get)
            reduced.append((members, last, remaining.index(last)+1, len(deleted)))
        for t in range(n+1):
            stats["quotas"] += 1
            changes = Counter()
            promoted = set()
            for members, last, after, removed in reduced:
                r = len(members)
                before = rank[last]
                assert after <= before <= after+removed
                if r == 1 and after <= t:
                    promoted.add(last)
                if r % 2:
                    changed = after <= t < before
                    distance = before-t
                else:
                    changed = before <= t and after > t-removed
                    distance = t+1-before
                if changed:
                    assert 1 <= distance <= sum(degrees[i] for i in members)
                    changes[r] += 1
                    stats[f"order {r} changes"] += 1
            color([i for i in order if i in promoted], t, pivots, internal, dirty)
            for r, count in changes.items():
                m = min(n, t+r*peak) if r % 2 else t
                bound = c*comb(m, r-1)
                if count > bound:
                    stats["degree term needed", t, r, count, bound] += 1
                if r >= 2:
                    bound += total*comb(m-1, r-2)
                assert count <= bound
    return stats


def controls():
    # Reuse each key across an entire axis. Break every score tie by row index.
    grid = list(product(((5, 7), (11, 13)), ((7, 11), (5, 13), (5, 11))))
    rows = range(len(grid))
    result = check(grid, permutations(rows))
    tied = (sorted(rows, key=lambda i: (-scores[i], i)) for scores in product((0, 1), repeat=6))
    ties = check(grid, tied)
    for counts in (result, ties):
        assert counts["internal conflict"] and counts["order 1 changes"]
        assert counts["order 2 changes"] and counts["order 3 changes"]
    print("Strict orders", dict(result))
    print("Binary scores", dict(ties))

    # At t=1 the second row enters by removing the first, attaining both bounds.
    sharp = [((5, 7), (11,)), ((5,), (7,))]
    pivots, internal, dirty = incidence(sharp)
    assert dirty == [set(), {0}] and max(map(len, internal)) == 1
    color([0, 1], 1, pivots, internal, dirty)
    assert check(sharp, [(0, 1)])["order 1 changes"] == 1

    # Four clean rows each have one different carrier below the cutoff.
    triples = [(5, 7, 11), (13, 17, 19), (23, 29, 31), (37, 41, 43)]
    first = [((a,), (b,)) for a, b, _ in triples]
    later = [((a, b), (p,)) for a, b, p in triples]
    assert check(first+later, [range(8)])["degree term needed", 4, 2, 5, 4] == 1
    print("Sharp two-row promotion and four-row degree counterexample passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact controls")
    controls()
