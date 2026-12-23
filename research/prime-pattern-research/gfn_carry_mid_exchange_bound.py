"""Bound free-separator schedules by keeping the two or three most recent sites."""

from argparse import ArgumentParser
from collections import Counter
from functools import cache
from itertools import combinations, permutations
from pathlib import Path
from random import Random

from gfn_carry_mid_cost import kernels, middle, opcode, pipeline
from gfn_carry_mid_free import MOVABLE, WEIGHTS, stretches
from gfn_carry_mid_limit import actual, constraints
from gfn_carry_mid_match import witness
from gfn_carry_mid_order import registers


REGION_CAP = 75_000
TOTAL_CAP = 350_000
TARGET = 13_818_560


def graph(run):
    """Only products form a fixed chain. Every register conflict adds an edge."""
    before = []
    consumers = [0]*len(run)
    writers = {}
    product = 0
    for i, (weight, dest, reads) in enumerate(run):
        required = product if weight else 0
        if weight:
            product = 1 << i
        for j, (_, prior, inputs) in enumerate(run[:i]):
            if prior == dest or prior in reads or dest in inputs:
                required |= 1 << j
        for r in reads:
            if r in writers:
                consumers[writers[r]] |= 1 << i
        writers[dest] = i
        before.append(required)
    return before, consumers


def reachable(mask, remaining, before, steps):
    """A consumer with at least 'steps' unfinished prerequisites is too distant."""
    relevant = mask & remaining
    check = relevant
    while check:
        bit = check & -check
        check -= bit
        if (before[bit.bit_length()-1] & remaining).bit_count() >= steps:
            relevant -= bit
    return relevant


def optimum(run, span, budget):
    """Minimize finish time with producer constraints from the last span sites."""
    assert span in (2, 3)
    before, consumers = graph(run)
    current = {((1 << len(run))-1, 0, 0, 0, 0): 0}
    expanded = 0
    for _ in run:
        if expanded + len(current) > budget:
            raise RuntimeError("state cap reached")
        expanded += len(current)
        following = {}
        options = {}
        earliest = {}
        for (left, *rest), time in current.items():
            if left not in earliest or time < earliest[left]:
                earliest[left] = time
        for (left, charge, three, two, one), time in current.items():
            if time >= earliest[left]+3:
                continue
            if left not in options:
                choices = []
                todo = left
                while todo:
                    bit = todo & -todo
                    todo -= bit
                    i = bit.bit_length()-1
                    if not before[i] & left:
                        choices.append((bit, run[i][0], consumers[i]))
                options[left] = choices
            for bit, weight, users in options[left]:
                gap = 1+charge if weight else 1
                if three & bit:
                    gap = 4
                elif two & bit:
                    gap = max(gap, 3)
                elif one & bit:
                    gap = max(gap, 2)

                remaining = left-bit
                fresh = reachable(users, remaining, before, span)
                second = last = 0
                if gap == 1:
                    second = reachable(three, remaining, before, span-1)
                    if span == 3:
                        last = reachable(two, remaining, before, 1)
                elif gap == 2:
                    last = reachable(three, remaining, before, 1)
                key = remaining, weight, fresh, second, last
                if key not in following or time+gap < following[key]:
                    following[key] = time+gap
        current = following
    return min(current.values()), expanded


def controls():
    rng = Random(20261221142)
    cases = legal = strict = 0
    for size in range(2, 8):
        for _ in range(10):
            run = [(rng.choice((0, 0, 1, 3)), rng.randrange(5),
                    {rng.randrange(6), rng.randrange(6)}) for _ in range(size)]
            uses = constraints(run)[2]
            edges = []
            for i, j in combinations(range(size), 2):
                a, x, r = run[i]
                b, y, s = run[j]
                if (a and b) or x == y or x in s or y in r:
                    edges.append((i, j))
            best = [4*size, 4*size]
            for order in permutations(range(size)):
                if any(order.index(i) > order.index(j) for i, j in edges):
                    continue
                legal += 1
                for k, span in enumerate((2, None)):
                    best[k] = min(best[k], actual(run, uses, order, 4, span))
            assert best == [optimum(run, width, REGION_CAP)[0] for width in (2, 3)]
            strict += best[0] < best[1]
            cases += 1
    assert strict
    print("Small cases, legal orders, strict", cases, legal, strict)


def audit(one, four):
    stats = Counter()

    @cache
    def price(code):
        run = [(WEIGHTS.get(opcode(s), 0), *registers(s, MOVABLE)) for s in code]
        if all(w for w, _, _ in run):
            return 0, 0, 0
        uses = constraints(run)[2]
        old = actual(run, uses, range(len(run)), 4)
        lower = actual(run, uses, range(len(run)), 1)-witness(code)[2]
        if old == lower:
            return 0, 0, 0
        results = []
        for span in (2, 3):
            budget = min(REGION_CAP, TOTAL_CAP-stats["total"])
            best, states = optimum(run, span, budget)
            stats["total"] += states
            stats[span] += states
            stats["peak", span] = max(stats["peak", span], states)
            results.append(best)
        stats["searched"] += 1
        two, three = results
        assert lower <= two <= three <= old
        pure = not any(w for w, _, _ in run)
        return old-two, old-three, (old-three if pure else 0)

    def estimate(code, counts, copies):
        result = Counter()
        for a, b in stretches(code, counts):
            weight = counts[a]*copies
            for key, saving in zip(("two", "three", "pure"), price(tuple(code[a:b])), strict=True):
                result[key] += weight*saving
        return result

    def analyze(folder):
        grids = []
        for name, code, _ in kernels(folder):
            if "6middle" in name:
                center = estimate(code, *middle(code))
            else:
                grids.append({role: estimate(code, counts, copies)
                              for role, counts, copies in pipeline(code)})
        assert len(grids) == 2 and grids[0] == grids[1]
        return dict(grids[0], middle=center)

    rows = analyze(one/"both_one")
    assert rows == analyze(four/"both_four")
    print("Unique, searched, states, peaks", price.cache_info().currsize, dict(stats))
    total = sum(rows.values(), Counter())
    print("Role, two-site ceiling, exact, exact from separator-only regions")
    for role, row in dict(rows, total=total).items():
        print(role, row["two"], row["three"], row["pure"])
    print("Excess over target", total["two"]-TARGET, total["three"]-TARGET)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("one", type=Path)
    parser.add_argument("four", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("enable schedule checks")
    controls()
    audit(args.one, args.four)
