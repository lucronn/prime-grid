"""Maximize separated multiply gaps with arbitrary legal separator order."""

from argparse import ArgumentParser
from collections import Counter
from itertools import combinations, product
from pathlib import Path
from random import Random

from gfn_carry_mid_interleave import conflict, intervals, minimum, streams, study


def optimize(weights, allowed, edges):
    """Return the maximum charge removed from an uninterrupted multiply stream."""
    lower = [a for a, _ in allowed]
    upper = [b for _, b in allowed]
    assert edges == sorted(edges) and all(i < j for i, j in edges)
    for i, j in edges:
        lower[j] = max(lower[i], lower[j])
    for i, j in reversed(edges):
        upper[i] = min(upper[i], upper[j])
    assert all(a <= b for a, b in zip(lower, upper, strict=True))

    # Process large rewards first. A gap has its own separator, with reassignment
    # along an alternating path allowed to protect all earlier accepted gaps.
    owner = [None]*len(allowed)

    def insert(gap, seen):
        for i, (left, right) in enumerate(zip(lower, upper, strict=True)):
            if i in seen or not left <= gap <= right:
                continue
            seen.add(i)
            if owner[i] is None or insert(owner[i], seen):
                owner[i] = gap
                return True
        return False

    reward = [0, *weights[:-1], 0] if weights else [0]
    best = 0
    gaps = range(1, len(weights))
    for gap in sorted(gaps, key=reward.__getitem__, reverse=True):
        if insert(gap, set()):
            best += reward[gap]

    # Every unmatched separator can use any of its allowed slots. Uncross
    # inverted edges while preserving the occupied set and reducing inversions.
    slots = [lower[i] if k is None else k for i, k in enumerate(owner)]
    changed = True
    while changed:
        changed = False
        for i, j in edges:
            if slots[i] > slots[j]:
                slots[i], slots[j] = slots[j], slots[i]
                changed = True
    assert all(allowed[i][0] <= k <= allowed[i][1] for i, k in enumerate(slots))
    assert all(slots[i] <= slots[j] for i, j in edges)
    assert sum(reward[k] for k in set(slots)) == best
    return best, slots


def controls():
    rng = Random(20261221)
    cases = assignments = strict = 0
    for n in range(1, 6):
        for count in range(1, 5):
            for _ in range(24):
                weights = [rng.choice((1, 3)) for _ in range(n)]
                reward = [0, *weights[:-1], 0]
                old = sorted(rng.randrange(n+1) for _ in range(count))
                allowed = [(rng.randrange(x+1), rng.randrange(x, n+1)) for x in old]
                edges = [(i, j) for i, j in combinations(range(count), 2) if rng.randrange(2)]
                best = 0
                for proposed in product(*(range(a, b+1) for a, b in allowed)):
                    assignments += 1
                    if all(proposed[i] <= proposed[j] for i, j in edges):
                        best = max(best, sum(reward[k] for k in set(proposed)))
                assert best == optimize(weights, allowed, edges)[0]
                strict += best < optimize(weights, allowed, [])[0]
                cases += 1
    assert strict > 0
    print("Cases, assignment vectors, strict", cases, assignments, strict)


def witness(run):
    weights, initial, clashes, separators = streams(run)
    edges = [(i, j) for i, j in combinations(range(len(separators)), 2)
             if conflict(separators[i], separators[j])]
    allowed = list(intervals(weights, initial, clashes, False))
    best, slots = optimize(weights, allowed, edges)
    # Verify all original instruction precedences directly in the merged order.
    for i, row in enumerate(clashes):
        assert all((initial[i] <= j)==(slots[i] <= j) for j in row)
    original = sum(weights[j-1] for j in set(initial) if 0 < j < len(weights))
    cost = sum(weights[:-1])-original
    stable = cost-minimum(weights, initial, clashes)
    assert 0 <= stable <= best-original <= cost
    return cost, stable, best-original, slots


def analyze(run):
    return witness(run)[:3]


def audit(one, four):
    controls()
    modes = ("stable", "matching")
    results = study(one/"both_one", analyze, modes)
    assert results == study(four/"both_four", analyze, modes)
    total = sum(results.values(), Counter())
    assert total["cost"] == 75_780_096 and total["stable"] == 13_070_464
    print("Role, stable saving, matching saving, additional")
    for role, row in (results | {"step": total}).items():
        print(role, row["stable"], row["matching"], row["matching"]-row["stable"])
    print("Remaining premium", 13_818_560-total["matching"])


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("one", type=Path)
    cli.add_argument("four", type=Path)
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("enable constructive checks")
    audit(args.one, args.four)
