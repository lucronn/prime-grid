"""Exact shortest paths for stable merges with finite producer delays."""

from argparse import ArgumentParser
from collections import Counter
from functools import cache
from itertools import combinations
from pathlib import Path
from random import Random

from gfn_carry_mid_cost import MULTIPLY, opcode
from gfn_carry_mid_delay import finish, producers
from gfn_carry_mid_interleave import SEPARATORS, conflict, minimum, streams, study
from gfn_carry_mid_order import registers


MAX_REGION = 25_000
MAX_TOTAL = 1_000_000
DELAYS = range(1, 5)


def precedence(ops, regs):
    """Each instruction needs a prefix of the opposite stream."""
    rows = ([], [])
    needs = []
    for i, op in enumerate(ops):
        stream = int(op not in MULTIPLY)
        opposite = rows[1-stream]
        count = next((j for j in reversed(range(1, len(opposite)+1))
                      if conflict(regs[i], regs[opposite[j-1]])), 0)
        needs.append(count)
        rows[stream].append(i)
    return rows, needs


def solve(ops, regs, delay, budget):
    """Finite-state earliest finish. Pending times are relative to the next free issue."""
    rows, needs = precedence(ops, regs)
    original = range(len(ops))
    parents, final = producers(regs, original)
    uses = [[] for _ in ops]
    for i, incoming in parents.items():
        for parent in incoming:
            uses[parent].append(i)

    states = {(0, 0, ()): (0, ())}
    expanded = 0
    for depth in original:
        if expanded+len(states) > budget:
            return None, expanded
        expanded += len(states)
        following = {}
        for (left, surcharge, pending), (time, order) in states.items():
            counts = left, depth-left
            for stream, row in enumerate(rows):
                count = counts[stream]
                if count == len(row):
                    continue
                i = row[count]
                if counts[1-stream] < needs[i]:
                    continue
                ready = dict(pending)
                wait = max(ready.pop(i, 0), 0 if stream else surcharge)
                future = {j: lag-wait-1 for j, lag in ready.items() if lag > wait+1}
                if delay > 1:
                    for consumer in uses[i]:
                        future[consumer] = delay-1
                charge = 0 if stream else (3 if ops[i] == "IMAD.HI" else 1)
                key = left+(stream==0), charge, tuple(sorted(future.items()))
                end = time+wait+1
                if key not in following or following[key][0] > end:
                    following[key] = end, order+(i,)
        assert following
        states = following
    best, order = min(states.values())
    assert producers(regs, order) == (parents, final)
    assert all([i for i in order if (ops[i] not in MULTIPLY)==bool(k)] == row
               for k, row in enumerate(rows))
    assert all(i < j or not conflict(regs[i], regs[j])
               for i, j in combinations(order, 2))
    assert finish(ops, order, parents, delay) == best
    return best, expanded


def brute(ops, regs, delay):
    incoming, _ = producers(regs, range(len(ops)))
    products = [i for i, op in enumerate(ops) if op in MULTIPLY]
    other = [i for i, op in enumerate(ops) if op not in MULTIPLY]
    times = []
    for slots in combinations(range(len(ops)), len(other)):
        a, b = iter(products), iter(other)
        order = [next(b) if i in slots else next(a) for i in range(len(ops))]
        if any(i > j and conflict(regs[i], regs[j]) for i, j in combinations(order, 2)):
            continue
        times.append(finish(ops, order, incoming, delay))
    return min(times)


def controls():
    rng = Random(202612211)
    count = 0
    for n in range(1, 10):
        for _ in range(12):
            ops = [rng.choice(("IMAD", "IMAD.HI", "LEA", "IADD3")) for _ in range(n)]
            regs = [(rng.randrange(6), {rng.randrange(6), rng.randrange(6)}) for _ in ops]
            for delay in DELAYS:
                assert solve(ops, regs, delay, MAX_REGION)[0] == brute(ops, regs, delay)
                count += 1
    ops = ["IMAD", "LEA", "IMAD"]
    regs = [(0, set()), (1, set()), (2, {0})]
    assert solve(ops, regs, 4, MAX_REGION)[0] == 5
    assert finish(ops, range(3), {0: (), 1: (), 2: ()}, 4) == 3
    assert solve(ops, regs, 4, 1) == (None, 1)
    print("Exhaustive comparisons", count, "omitted producer 5 -> 3")


def audit(one, four):
    stats = Counter()

    @cache
    def evaluate(run):
        ops = list(map(opcode, run))
        regs = [registers(line, MULTIPLY+SEPARATORS) for line in run]
        incoming, _ = producers(regs, range(len(ops)))
        weights, starts, blocked, _ = streams(run)
        lower = len(ops)+minimum(weights, starts, blocked)
        result = [len(ops)]
        for delay in DELAYS:
            original = finish(ops, range(len(ops)), incoming, delay)
            budget = min(MAX_REGION, MAX_TOTAL-stats["states"])
            if not weights or not starts or original == lower:
                best, count = original, 0
                stats["trivial"] += 1
            else:
                best, count = solve(ops, regs, delay, budget)
            if delay == 1:
                assert best == lower
            stats["states"] += count
            stats["peak"] = max(stats["peak"], count)
            if best is None:
                stats["capped"] += 1
                result.extend((0, original-lower))
            else:
                assert lower <= best <= original
                result.extend((original-best, original-best))
        return tuple(result)

    def analyze(run):
        return evaluate(tuple(run))

    keys = tuple((d, side) for d in DELAYS for side in ("min", "max"))
    rows = study(one/"both_one", analyze, keys)
    assert rows == study(four/"both_four", analyze, keys)
    totals = sum(rows.values(), Counter())
    assert totals[1, "min"] == totals[1, "max"] == 13_070_464
    print("Unique regions", evaluate.cache_info().currsize, dict(stats))
    for role, row in rows.items():
        print(role, "at four", row[4, "min"], row[4, "max"])
    for d in DELAYS:
        lo, hi = totals[d, "min"], totals[d, "max"]
        print("Delay, saving interval, gap interval", d, lo, hi, 13_818_560-hi, 13_818_560-lo)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("one", type=Path)
    cli.add_argument("four", type=Path)
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("enable optimum checks")
    controls()
    audit(args.one, args.four)
