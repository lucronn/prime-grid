"""Bound fixed free-separator exchanges using the nearest external register sites."""

from argparse import ArgumentParser
from collections import Counter
from functools import cache
from itertools import product
from pathlib import Path
import re

from gfn_carry_mid_cost import MULTIPLY, kernels, middle, opcode, pipeline, target
from gfn_carry_mid_delay import finish, producers
from gfn_carry_mid_exchange import PER_RUN, PREMIUM, solve
from gfn_carry_mid_free import MOVABLE, WEIGHTS, stretches
from gfn_carry_mid_match import witness
from gfn_carry_mid_order import registers


REGISTER = re.compile(r"(?<![A-Z])R\d+")
FLOW = ("BRA", "CALL", "BSSY", "RET", "BSYNC", "EXIT")


def group(reg, count):
    if not REGISTER.fullmatch(reg):
        assert reg == "RZ" or not REGISTER.search(reg)
        return set()
    return {f"R{int(reg[1:])+k}" for k in range(count)}


def external(line):
    """Conservative general-register read/write sets for nearby non-control sites."""
    op = opcode(line)
    args = line.split(op+" ", 1)[1].split(", ")
    if op.startswith(("ISETP", "ST", "ULDC", "WARPSYNC", "BAR.")):
        reads = set(REGISTER.findall(line))
        if op == "STS.128":
            reads.update(group(args[-1], 4))
        return set(), reads
    assert op.startswith(("IADD3", "IMAD", "LDG", "LDS", "LEA", "LOP3",
                          "MOV", "SEL", "SHF"))
    if op.startswith("SHFL"):
        args = args[1:]
    width = 1
    if op.startswith(("LDG", "LDS")):
        width = 4 if ".128" in op else 2 if ".64" in op else 1
    elif op.startswith("IMAD.WIDE"):
        width = 2
    writes = group(args[0], width)
    reads = set(REGISTER.findall(" ".join(args[1:])))
    if op.startswith("LDG"):
        for source in list(reads):
            reads.update(group(source, 2))
    if op.startswith(("IMAD.WIDE", "IMAD.HI")):
        reads.update(group(args[-1], 2))
    return writes, reads


@cache
def selection(lines):
    ops = list(map(opcode, lines))
    if all(op in MULTIPLY for op in ops):
        return None
    regs = [registers(s, MOVABLE) for s in lines]
    prior = range(len(lines))
    parents, final = producers(regs, prior)
    old = finish(ops, prior, parents, 4)
    if old == finish(ops, prior, parents, 1)-witness(lines)[2]:
        return None
    best, _, order = solve(ops, regs, 4, PER_RUN)
    assert order is not None
    if old == best:
        return None
    assert len(lines) >= 3
    inputs = {}
    written = set()
    for i, (dest, reads) in enumerate(regs):
        for r in reads-written:
            inputs.setdefault(r, set()).add(i)
        written.add(dest)
    return order, old-best, parents, inputs, final


def worst(lines, releases, tails):
    order, isolated, parents, inputs, final = selection(lines)
    weights = [WEIGHTS.get(opcode(line), 0) for line in lines]

    def cost(path, source, sink):
        seen = inputs.get(source, ())
        issue = [0]*len(lines)
        time = charge = 0
        for i in path:
            if weights[i]:
                time += charge
            if i in seen:
                time = max(time, releases[source])
            for j in parents[i]:
                time = max(time, issue[j]+4)
            issue[i] = time
            time += 1
            charge = weights[i]
        if sink is not None:
            time = max(time, issue[final[sink]]+1+tails[sink])
        return time

    early = set(order[:3])
    late = set(order[-3:])
    starts = [r for r in releases if inputs[r] & early]
    ends = [r for r in tails if final[r] in late]
    original = range(len(lines))
    bound = min(cost(original, a, b)-cost(order, a, b)
                for a, b in product([None, *starts], [None, *ends]))
    assert bound <= isolated
    return max(bound, 0)


def margins(code, proposal, a, b, entries, immediate):
    lines = tuple(code[a:b])
    order, _, _, inputs, final = selection(lines)
    early = set(order[:3]) | set(range(3))
    late = set(order[-3:]) | set(range(len(lines)-3, len(lines)))
    caps = {}, {}
    for side, wires in enumerate((inputs, final)):
        for rank in range(1, 4):
            pc = b+rank-1 if side else a-rank
            # A transfer destroys the known straight-line predecessor/successor chain.
            unknown = not 0 <= pc < len(code) or (not side and pc+1 in entries)
            if unknown or opcode(code[pc]).startswith(FLOW):
                if rank == 1:
                    immediate.add((side, "unknown" if unknown else opcode(code[pc])))
                for r in wires:
                    caps[side].setdefault(r, 4-rank)
                break
            for line in {code[pc], proposal[pc]}:
                touched = external(line)[side] & wires.keys()
                for r in touched:
                    caps[side].setdefault(r, 4-rank)
                    relevant = final[r] in late if side else bool(inputs[r] & early)
                    if rank == 1 and relevant:
                        immediate.add((side, opcode(line)))
    return caps


def estimate(code, counts, copies, policy):
    entries = {target(s) for s in code if opcode(s).startswith(("BRA", "CALL", "BSSY"))}
    entries.update(i+1 for i, s in enumerate(code) if opcode(s).startswith("CALL"))
    proposal = list(code)
    changed = []
    for a, b in stretches(code, counts):
        chosen = selection(tuple(code[a:b]))
        if chosen is None:
            continue
        order, saving, *_ = chosen
        proposal[a:b] = [code[a+i] for i in order]
        changed.append((a, b, saving))
    totals = Counter()
    for a, b, saving in changed:
        weight = copies*counts[a]
        immediate = set()
        left, right = margins(code, proposal, a, b, entries, immediate)
        lines = tuple(code[a:b])
        guarantee = worst(lines, left, right)
        assert policy.setdefault((a, b), guarantee > 0) == (guarantee > 0)
        totals["isolated"] += weight*saving
        totals["bounded"] += weight*guarantee
        totals["fallback"] += weight*(guarantee == 0)
        totals["changed"] += weight
        for side, tag in immediate:
            totals[side, tag] += weight
            entry = {r: 3 for r, d in left.items() if not side and d == 3}
            tail = {r: 3 for r, d in right.items() if side and d == 3}
            totals[side+2, tag] += weight*(saving-worst(lines, entry, tail))
    return totals


def audit(folder):
    grids = []
    for name, code, _ in kernels(folder):
        policy = {}
        if "6middle" in name:
            center = estimate(code, *middle(code), policy)
        else:
            grids.append({role: estimate(code, counts, copies, policy)
                          for role, counts, copies in pipeline(code)})
    assert len(grids) == 2 and grids[0] == grids[1]
    return dict(grids[0], middle=center)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("one", type=Path)
    parser.add_argument("four", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("enable schedule checks")
    rows = audit(args.one/"both_one")
    assert rows == audit(args.four/"both_four")
    total = sum(rows.values(), Counter())
    assert total["isolated"] == 14_085_920
    print("Role, changed, fallback, isolated, bounded")
    for role, row in dict(rows, total=total).items():
        print(role, *(row[k] for k in ("changed", "fallback", "isolated", "bounded")))
    print("Margin", total["bounded"]-PREMIUM)
    for side in range(4):
        print("Immediate", side, sorted((k[1], v) for k, v in total.items()
                                        if isinstance(k, tuple) and k[0] == side))
