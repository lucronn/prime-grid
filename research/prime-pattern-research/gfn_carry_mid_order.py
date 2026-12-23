"""Exact adjacency price of all permutations within multiplied runs."""

from argparse import ArgumentParser
from collections import Counter
from itertools import combinations, permutations, product
from pathlib import Path
import re

from gfn_carry_mid_cost import MULTIPLY, kernels, middle, opcode, pipeline, target


def best(weights, blocked):
    """The last operation is free of the adjacency surcharge. It must be a sink."""
    return sum(weights)-max(w for i, w in enumerate(weights) if i not in blocked)


def exhaustive():
    cases = strict = 0
    for n in range(1, 5):
        indices = range(n)
        pairs = list(combinations(indices, 2))
        for mask in range(1 << len(pairs)):
            edges = [pair for i, pair in enumerate(pairs) if mask & (1 << i)]
            legal = [order for order in permutations(indices)
                     if all(order.index(i)<order.index(j) for i, j in edges)]
            for weights in product((1, 3), repeat=n):
                brute = min(sum(weights[i] for i in order[:-1]) for order in legal)
                assert brute == best(weights, {i for i, _ in edges})
                strict += brute > best(weights, set())
                cases += 1
    assert strict > 0
    print("Exhaustive, strict", cases, strict)


def registers(line, allowed=MULTIPLY):
    fields = line.replace(",", "").split()
    op, dest, x, y, z = fields
    assert op in allowed and re.fullmatch(r"R\d+", dest)
    reads = set(re.findall(r"(?<![A-Z])R\d+", " ".join((x, y, z))))
    if op == "IMAD.HI" and re.fullmatch(r"R\d+", z):
        # Conservatively keep both halves of a register-pair addend live.
        assert int(z[1:])%2 == 0
        reads.add(f"R{int(z[1:])+1}")
    return dest, reads


def dependencies(run):
    blocked = set()
    later_reads, later_writes = set(), set()
    for i in reversed(range(len(run))):
        dest, reads = registers(run[i])
        if dest in later_writes or dest in later_reads or reads & later_writes:
            blocked.add(i)
        later_writes.add(dest)
        later_reads.update(reads)
    return blocked


def runs(code, counts, repeats):
    entries = {target(s) for s in code if opcode(s).startswith("BRA")}
    totals = Counter()
    first = 0
    while first < len(code):
        if opcode(code[first]) not in MULTIPLY:
            first += 1
            continue
        end = first+1
        while end < len(code) and opcode(code[end]) in MULTIPLY:
            assert end not in entries and counts[end] == counts[first]
            end += 1
        ops = code[first:end]
        assert not any(s.startswith("@") for s in ops)
        weights = [3 if opcode(s) == "IMAD.HI" else 1 for s in ops]
        actual = sum(weights[:-1])
        free = best(weights, set())
        fixed = best(weights, dependencies(ops))
        assert 0 <= free <= fixed <= actual
        n = repeats*counts[first]
        totals["runs"] += n
        totals["old"] += n*actual
        totals["free"] += n*(actual-free)
        totals["registers"] += n*(actual-fixed)
        first = end
    return totals


def summarize(folder):
    all_roles = []
    for name, code, _ in kernels(folder):
        if "6middle" in name:
            center = runs(code, *middle(code))
        else:
            all_roles.append({role: runs(code, counts, n) for role, counts, n in pipeline(code)})
    assert len(all_roles)==2 and all_roles[0]==all_roles[1]
    return dict(all_roles[0], middle=center)


def audit(one, four):
    exhaustive()
    for arm, price in (("control", 23_352_032+3*11_406_528), ("both", 27_784_608+3*15_998_496)):
        rows = summarize(one/(arm+"_one"))
        assert rows == summarize(four/(arm+"_four"))
        total = sum(rows.values(), Counter())
        assert total["old"] == price
        for role, row in rows.items():
            print(arm, role, *[row[k] for k in ("runs", "old", "free", "registers")])
        print(arm, "total", total)
    penalty = 13_818_560
    print("Remaining distance after free or register-constrained permutations",
          penalty-total["free"], penalty-total["registers"])


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("one", type=Path)
    cli.add_argument("four", type=Path)
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("enable exact checks")
    audit(args.one, args.four)
