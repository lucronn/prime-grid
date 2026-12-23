"""Optimize adjacency over stable merges of two arithmetic instruction streams."""

from argparse import ArgumentParser
from collections import Counter
from itertools import combinations
from pathlib import Path
from random import Random

from gfn_carry_mid_cost import MULTIPLY, kernels, middle, opcode, pipeline, target
from gfn_carry_mid_order import registers


SEPARATORS = ("IADD3", "LEA", "SHF.L.U32", "SHF.R.S32.HI")
MODES = ("free", "ordered", "one")


def movable(line):
    if opcode(line) in MULTIPLY:
        return True
    return opcode(line) in SEPARATORS and len(line.split()) == 5 and not line.startswith("@")


def conflict(a, b):
    return a[0] == b[0] or a[0] in b[1] or b[0] in a[1]


def intervals(weights, initial, clashes, limited):
    """Limit crossing at the nearest conflicting multiply on each side."""
    n = len(weights)
    for i, original in enumerate(initial):
        left, right = 0, n
        for j in clashes[i]:
            if j < original:
                left = max(left, j+1)
            else:
                right = min(right, j)
        if limited:
            # The neighboring old slots enforce displacement on multiplies as well.
            left = max(left, original-1, initial[i-1] if i else 0)
            right = min(right, original+1, initial[i+1] if i+1<len(initial) else n)
        assert left <= original <= right
        yield left, right


def minimum(weights, initial, clashes, limited=False):
    """Maximize the weight of distinct interior gaps occupied by separators."""
    if not weights:
        return 0
    gains = [0, *weights[:-1], 0]
    total = sum(gains)
    impossible = -total-1
    values = [0]+[impossible]*len(weights)
    for lo, hi in intervals(weights, initial, clashes, limited):
        prefix = impossible
        for j in range(len(values)):
            repeated = values[j]
            values[j] = max(repeated, prefix+gains[j]) if lo <= j <= hi else impossible
            prefix = max(prefix, repeated)
    assert 0 <= max(values) <= total
    return total-max(values)


def brute(weights, initial, clashes, limited):
    """Enumerate actual word positions, checking both streams independently."""
    width = len(weights)+len(initial)
    old = [i+j for i, j in enumerate(initial)]
    prior = [i for i in range(width) if i not in old]
    best = sum(weights)
    for pos in combinations(range(width), len(initial)):
        sequence = [i for i in range(width) if i not in pos]
        if limited and any(abs(a-b)>1 for a, b in zip((*old,*prior), (*pos,*sequence), strict=True)):
            continue
        if any((old[i] < prior[j]) != (pos[i] < sequence[j])
               for i, row in enumerate(clashes) for j in row):
            continue
        price = sum(weights[j] for j, k in enumerate(sequence[:-1]) if sequence[j+1]==k+1)
        best = min(best, price)
    return best


def controls():
    rng = Random(20261221)
    tested = 0
    for length in range(1, 10):
        for n in range(length+1):
            for _ in range(10):
                w = [rng.choice((1, 3)) for _ in range(n)]
                old = sorted(rng.randrange(n+1) for _ in range(length-n))
                blocks = [[j for j in range(n) if not rng.randrange(4)] for _ in old]
                for limited in (False, True):
                    assert minimum(w, old, blocks, limited) == brute(w, old, blocks, limited)
                    tested += 1
    print("Small merge tests", tested)


def streams(run):
    products, separators, initial, weights = [], [], [], []
    for line in run:
        if opcode(line) in MULTIPLY:
            products.append(registers(line))
            weights.append(3 if opcode(line)=="IMAD.HI" else 1)
        else:
            # All movable separators have a single 32-bit destination.
            separators.append(registers(line, SEPARATORS))
            initial.append(len(products))
    clashes = [[j for j, op in enumerate(products) if conflict(sep, op)] for sep in separators]
    return weights, initial, clashes, separators


def analyze(run):
    weights, initial, clashes, _ = streams(run)
    occupied = set(initial)
    actual = sum(w for j, w in enumerate(weights[:-1], 1) if j not in occupied)
    free = minimum(weights, initial, [[] for _ in initial])
    ordered = minimum(weights, initial, clashes)
    one = minimum(weights, initial, clashes, limited=True)
    assert 0 <= free <= ordered <= one <= actual
    return actual, actual-free, actual-ordered, actual-one


def regions(code):
    targets = {target(line) for line in code if opcode(line).startswith("BRA")}
    start = 0
    while start < len(code):
        if not movable(code[start]):
            start += 1
            continue
        end = start+1
        while end < len(code) and movable(code[end]):
            assert end not in targets
            end += 1
        yield start, end
        start = end


def price(code, rows, analyze_run=analyze, modes=MODES):
    totals = {role: Counter() for role in rows}
    for start, end in regions(code):
        values = analyze_run(code[start:end])
        for role, (counts, repeat) in rows.items():
            assert all(counts[pc]==counts[start] for pc in range(start, end))
            for key, value in zip(("cost", *modes), values, strict=True):
                totals[role][key] += value*counts[start]*repeat
    return totals


def study(folder, analyze_run=analyze, modes=MODES):
    grids = []
    for name, code, _ in kernels(folder):
        if "6middle" in name:
            center = price(code, {"middle": middle(code)}, analyze_run, modes)
        else:
            rows = {role: (counts, n) for role, counts, n in pipeline(code)}
            grids.append(price(code, rows, analyze_run, modes))
    assert len(grids)==2 and grids[0]==grids[1]
    return grids[0] | center


def audit(one, four):
    controls()
    first = study(one/"both_one")
    assert first == study(four/"both_four")
    total = sum(first.values(), Counter())
    assert total["cost"] == 75_780_096 and total["free"] > total["ordered"]
    print("Role, observed adjacency, savings free, register order, displacement one")
    for role, row in (first | {"step": total}).items():
        print(role, row["cost"], *(row[k] for k in MODES))
    print("Distance remaining above control", *(13_818_560-total[k] for k in MODES))


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("one", type=Path)
    cli.add_argument("four", type=Path)
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    audit(args.one, args.four)
