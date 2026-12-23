"""Minimum issue cost for fixed multiply order and arbitrary legal separators."""

from argparse import ArgumentParser
from collections import Counter
from functools import cache
from itertools import combinations, permutations
from pathlib import Path
from random import Random

from gfn_carry_mid_cost import MULTIPLY, opcode
from gfn_carry_mid_delay import finish, producers
from gfn_carry_mid_exact import MAX_REGION, solve as stable
from gfn_carry_mid_interleave import SEPARATORS, conflict, intervals, study
from gfn_carry_mid_match import optimize, witness
from gfn_carry_mid_order import registers


PER_RUN = 35_000
TOTAL = 500_000
PREMIUM = 13_818_560


def legal(ops, regs, order):
    return all(i < j or not (conflict(regs[i], regs[j]) or
                             (ops[i] in MULTIPLY and ops[j] in MULTIPLY))
               for i, j in combinations(order, 2))


def nondominated(states):
    """Compare absolute readiness on every unfinished consumer at a fixed issued set."""
    groups = {}
    for key, (time, path) in states.items():
        done, surcharge, waits = key
        strength = surcharge + sum(mask.bit_count() for mask in waits)
        groups.setdefault(done, []).append((time, strength, surcharge, waits, path))
    kept = {}
    for done, group in groups.items():
        frontier = []
        for time, _, charge, waits, path in sorted(group):
            for earlier, old_charge, old_waits in frontier:
                delta = time-earlier
                if old_charge <= charge+delta and all(
                        mask & ~waits[i] == 0 for i, mask in enumerate(old_waits[delta:])):
                    break
            else:
                frontier.append((time, charge, waits))
                kept[done, charge, waits] = time, path
    return kept


def solve(ops, regs, delay, budget, *, prune=True, entry=None, tail=None, cuts=()):
    size = len(ops)
    prior = range(size)
    incoming, final = producers(regs, prior)
    requirements = [0]*size
    uses = [0]*size
    # A fixed wait slot must retain the entire prefix it originally guarded.
    for cut in cuts:
        assert 0 <= cut < size
        for i in range(cut, size):
            requirements[i] |= (1 << cut)-1
    for i, j in combinations(prior, 2):
        if conflict(regs[i], regs[j]) or (ops[i] in MULTIPLY and ops[j] in MULTIPLY):
            requirements[j] |= 1 << i
        if i in incoming[j]:
            uses[i] |= 1 << j

    # Entry h in waits contains consumers waiting at least h+1 issue units.
    # A virtual terminal consumer represents outstanding final-write margins.
    sink = 1 << size
    levels = range(delay-1)
    releases = entry or [0]*size
    margins = tail or [0]*size
    assert len(releases) == len(margins) == size
    assert all(0 <= value < delay for value in (*releases, *margins))
    initial = tuple(sum(1 << i for i in prior if releases[i] > h) for h in levels)
    fresh = [tuple(uses[i] | (sink if margins[i] > h else 0) for h in levels) for i in prior]
    states = {(0, 0, initial): (0, ())}
    expanded = 0
    for _ in prior:
        if expanded+len(states) > budget:
            return None, expanded, None
        expanded += len(states)
        following = {}
        for (done, surcharge, waits), (time, path) in states.items():
            for i, req in enumerate(requirements):
                bit = 1 << i
                if done & bit or req & ~done:
                    continue
                latency = sum(bool(mask & bit) for mask in waits)
                product = ops[i] in MULTIPLY
                spent = 1 + max(latency, surcharge if product else 0)
                future = tuple(fresh[i][h] | (waits[h+spent] if h+spent < delay-1 else 0)
                               for h in levels)
                charge = (3 if ops[i] == "IMAD.HI" else 1) if product else 0
                key = done | bit, charge, future
                end = time+spent
                if key not in following or end < following[key][0]:
                    following[key] = end, path+(i,)
        assert following
        states = nondominated(following) if prune else following
    best, order = min((time+sum(bool(mask & sink) for mask in waits), path)
                      for (_, _, waits), (time, path) in states.items())
    assert sorted(order) == list(prior) and legal(ops, regs, order)
    assert all(set(order[:cut]) == set(range(cut)) for cut in cuts)
    assert producers(regs, order) == (incoming, final)
    if entry is None and tail is None:
        assert finish(ops, order, incoming, delay) == best
    return best, expanded, order


def adjacency(ops, regs):
    products = [i for i, op in enumerate(ops) if op in MULTIPLY]
    other = [i for i, op in enumerate(ops) if op not in MULTIPLY]
    initial = [sum(i < j for i in products) for j in other]
    weights = [3 if ops[i] == "IMAD.HI" else 1 for i in products]
    clashes = [[k for k, i in enumerate(products) if conflict(regs[i], regs[j])] for j in other]
    edges = [(i, j) for i, j in combinations(range(len(other)), 2)
             if conflict(regs[other[i]], regs[other[j]])]
    best, _ = optimize(weights, list(intervals(weights, initial, clashes, False)), edges)
    return len(ops)+sum(weights[:-1])-best


def controls():
    rng = Random(202612212)
    cases = orders = improved = 0
    for n in range(1, 8):
        for _ in range(12):
            ops = [rng.choice(("IMAD", "IMAD.HI", "LEA", "IADD3")) for _ in range(n)]
            regs = [(rng.randrange(9), {rng.randrange(9), rng.randrange(9)}) for _ in ops]
            incoming, _ = producers(regs, range(n))
            choices = [order for order in permutations(range(n)) if legal(ops, regs, order)]
            orders += len(choices)
            for d in (1, 2, 3, 4):
                best = min(finish(ops, order, incoming, d) for order in choices)
                assert solve(ops, regs, d, PER_RUN)[0] == best
                if d == 1:
                    assert best == adjacency(ops, regs)
                improved += best < stable(ops, regs, d, MAX_REGION)[0]
                cases += 1
    assert solve(ops, regs, 4, 1) == (None, 1, None)
    assert improved
    print("Exhaustive cases, legal orders, improvements", cases, orders, improved)


def audit(one, four):
    stats = Counter()

    @cache
    def evaluate(run):
        ops = list(map(opcode, run))
        regs = [registers(line, MULTIPLY+SEPARATORS) for line in run]
        parents, _ = producers(regs, range(len(run)))
        old = finish(ops, range(len(run)), parents, 4)
        _, _, gain, _ = witness(run)
        lower = finish(ops, range(len(run)), parents, 1)-gain
        if old == lower or all(op in MULTIPLY for op in ops):
            stats["trivial"] += 1
            return old, 0, 0, 0
        control, _ = stable(ops, regs, 4, MAX_REGION)
        assert lower <= control <= old
        if lower == control:
            stats["stable_tight"] += 1
            return old, old-control, old-control, old-control
        best, count, _ = solve(ops, regs, 4, min(PER_RUN, TOTAL-stats["expanded"]))
        stats["expanded"] += count
        stats["peak"] = max(stats["peak"], count)
        check, before, _ = solve(ops, regs, 4, min(PER_RUN, TOTAL-stats["raw"]), prune=False)
        stats["raw"] += before
        if check is not None:
            assert best == check
        else:
            stats["old_caps"] += 1
            print("Old cap, length, products, lower, stable, new, states",
                  len(ops), sum(op in MULTIPLY for op in ops), lower, control, best, count)
        if best is None:
            stats["capped"] += 1
            return old, old-control, old-control, old-lower
        assert lower <= best <= control
        stats["strict"] += best < control
        return old, old-control, old-best, old-best

    def region(run):
        return evaluate(tuple(run))

    keys = ("stable", "low", "high")
    rows = study(one/"both_one", region, keys)
    assert rows == study(four/"both_four", region, keys)
    total = sum(rows.values(), Counter())
    assert total["stable"] == 11_648_960
    print("Strings, states", evaluate.cache_info().currsize, dict(stats))
    for role, row in (rows | {"total": total}).items():
        print(role, *(row[k] for k in keys))
    print("Remaining premium", PREMIUM-total["high"], PREMIUM-total["low"])


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("one", type=Path)
    cli.add_argument("four", type=Path)
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("enable legality checks")
    controls()
    audit(args.one, args.four)
