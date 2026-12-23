"""Reprice the constructive gap assignment under true register delays."""

from argparse import ArgumentParser
from collections import Counter
from itertools import accumulate
from pathlib import Path

from gfn_carry_mid_cost import MULTIPLY, kernels, middle, opcode, pipeline
from gfn_carry_mid_interleave import SEPARATORS, regions
from gfn_carry_mid_match import witness
from gfn_carry_mid_order import registers


DELAYS = range(1, 7)


def reordered(ops, slots):
    products = [i for i, op in enumerate(ops) if op in MULTIPLY]
    gaps = [[] for _ in range(len(products)+1)]
    separators = [i for i, op in enumerate(ops) if op not in MULTIPLY]
    for i, k in zip(separators, slots, strict=True):
        gaps[k].append(i)
    result = []
    for k, product in enumerate(products):
        result.extend(gaps[k])
        result.append(product)
    result.extend(gaps[-1])
    assert sorted(result) == list(range(len(ops)))
    return result


def producers(regs, order):
    previous = {}
    inputs = {}
    for i in order:
        written, read = regs[i]
        inputs[i] = {previous[r] for r in read if r in previous}
        previous[written] = i
    return inputs, previous


def finish(ops, order, incoming, delay):
    times = [0]*len(order)
    current = 0
    previous = None
    for i in order:
        if previous in MULTIPLY and ops[i] in MULTIPLY:
            current += 3 if previous == "IMAD.HI" else 1
        for producer in incoming[i]:
            current = max(current, times[producer]+delay)
        times[i] = current
        current += 1
        previous = ops[i]
    return current


def costs(run, controls):
    ops = list(map(opcode, run))
    regs = [registers(line, MULTIPLY+SEPARATORS) for line in run]
    _, _, saving, slots = witness(run)
    old = range(len(run))
    new = reordered(ops, slots)
    incoming, last = producers(regs, old)
    assert producers(regs, new) == (incoming, last)
    issued = list(accumulate(((word>>41)&15 for word in controls), initial=0))
    gaps = Counter(issued[i]-issued[j] for i, sources in incoming.items() for j in sources)
    gains = Counter()
    for delay in DELAYS:
        gains[delay] = finish(ops, old, incoming, delay)-finish(ops, new, incoming, delay)
    assert gains[1] == saving
    return gains, gaps


def build(folder):
    pipelines = []
    for name, code, control in kernels(folder):
        if "6middle" in name:
            rows = {"middle": middle(code)}
        else:
            rows = {role: (counts, n) for role, counts, n in pipeline(code)}
        totals = {role: Counter() for role in rows}
        gaps = Counter()
        for start, end in regions(code):
            gains, histogram = costs(code[start:end], control[start:end])
            for role, (counts, copies) in rows.items():
                weight = counts[start]*copies
                assert all(counts[i]==counts[start] for i in range(start, end))
                for delay, amount in gains.items():
                    totals[role][delay] += weight*amount
                for gap, n in histogram.items():
                    gaps[gap] += weight*n
        if "6middle" in name:
            center = totals, gaps
        else:
            pipelines.append((totals, gaps))
    assert len(pipelines)==2 and pipelines[0]==pipelines[1]
    totals, gaps = pipelines[0]
    return totals | center[0], gaps+center[1]


def audit(one, four):
    rows, gaps = build(one/"both_one")
    assert (rows, gaps) == build(four/"both_four")
    assert min(gaps) >= 1
    print("Minimum observed gap, total edges", min(gaps), gaps.total())
    for role, row in rows.items():
        print(role, *(row[d] for d in DELAYS))
    gains = [sum(row[d] for row in rows.values()) for d in DELAYS]
    assert gains[0] == 15_912_864
    print("L, violating measured edges, saving, net premium")
    for d, gain in zip(DELAYS, gains, strict=True):
        print(d, sum(n for gap, n in gaps.items() if gap < d), gain, 13_818_560-gain)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("one", type=Path)
    cli.add_argument("four", type=Path)
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("enable directed delay checks")
    audit(args.one, args.four)
