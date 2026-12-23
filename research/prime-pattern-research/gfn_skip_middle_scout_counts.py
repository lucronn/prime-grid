"""Trace the six weighted and five ordinary paths in the terminal middle kernel."""

from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
import re

from gfn_skip_counts import instructions, opcode
from gfn_skip_divide8_sass import GROUPS, PER_FIELD
from gfn_skip_root_stalls import controls, metrics
from gfn_skip_signal_counts import MIDDLE, offsets, pcs
from gfn_skip_slope_counts import target


def paths(code):
    """Resolve the field comparison and independently count both sides of its diamond."""
    stop = code.index("EXIT")
    jumps = [i for i, s in enumerate(code[:stop])
             if opcode(s).startswith(("BRA", "JMP", "BRX", "CALL", "RET", "BSSY", "BSYNC", "EXIT"))]
    branch, skip = jumps
    assert opcode(code[branch]) == "BRA" and code[skip].startswith("BRA ")
    assert [i for i, s in enumerate(code[:stop]) if s.startswith("@")] == [branch]
    test, = [i for i, s in enumerate(code[:branch]) if "0x4108000" in s]
    comparison = re.fullmatch(r"ISETP\.(GT|GE)\.AND (P\d+), PT, (R\d+), (0x4108000[01]), PT",
                              code[test])
    assert comparison
    op, predicate, q, threshold = comparison.groups()
    assert int(threshold, 16)+(op == "GT") == 1_091_043_329
    assert any(s.startswith("LDG.E.64.SYS "+q+", [") for s in code[:test])
    assert not any(" "+predicate+"," in s for s in code[test+1:branch])
    guard = code[branch].split()[0]
    assert guard in ("@"+predicate, "@!"+predicate)
    right = target(code[branch])
    join = target(code[skip])
    assert branch < skip < right == skip+1 < join < stop
    correction, = [i for i, s in enumerate(code) if "LDG.E.64.SYS" in s and "0x2b3380" in s]
    result = {}
    for group in GROUPS:
        take = (guard == "@"+predicate) == (group == "S")
        pc = 0
        visits = []
        while pc <= stop:
            visits.append(pc)
            if pc == skip or (pc == branch and take):
                pc = target(code[pc])
            else:
                pc += 1
        omitted = right-branch-1 if take else join-right
        assert visits[-1] == stop and len(visits) == stop+1-omitted
        assert (correction in visits) == (group == "S")
        result[group] = visits
    return (test, branch, skip, join, stop), result


def resources(folder, name):
    report = (folder/"resource.txt").read_text()
    row = re.search(rf"Function {name}:\s+REG:(\d+) STACK:(\d+) SHARED:(\d+) LOCAL:(\d+)", report)
    regs, stack, shared, local = map(int, row.groups())
    assert shared == 17408
    compiler = (folder/"compiler.txt").read_text()
    entry, = [part for part in compiler.split("Compiling entry function '") if part.startswith(name+"'")]
    usage = re.search(r"(\d+) bytes stack frame, (\d+) bytes spill stores, (\d+) bytes spill loads", entry)
    assert int(usage[1]) == stack and f"Used {regs} registers" in entry
    allocated = ((regs+7)//8)*8*256
    blocks = min(4, 65536//allocated, 65536//shared)
    return regs, blocks, stack, local, int(usage[2]), int(usage[3])


def data_addresses(code):
    """Group constant displacements by the last data-base definition, allowing register reuse."""
    loads = pcs(code, "LDG.E.SYS")[:16]
    stores = pcs(code, "STG.E.SYS")
    groups = ([], [])
    current = {}
    for i, line in enumerate(code):
        side = int(i > loads[-1])
        if "c[0x0][0x160]" in line:
            assert opcode(line).startswith("IMAD.WIDE")
            base = line.split()[1].rstrip(",")
            current[base] = []
            groups[side].append(current[base])
        if i in loads or i in stores:
            (base, disp), = offsets(code, [i])
            current[base].append(disp)
    counts = tuple(len(group) for group in groups)
    assert counts in ((13, 9), (4, 2))
    for side, group in enumerate(groups):
        assert sum(map(len, group)) == 16
        for digits in group:
            assert digits and sorted(digits) == [1024*j for j in range(len(digits))]
            if counts == (4, 2):
                assert len(digits) == (4, 8)[side]
    return counts


def profile(code, schedule, visits):
    ops = Counter(opcode(code[i]) for i in visits)
    assert ops["BAR.SYNC"] == 2 and ops["STG.E.SYS"] == 16
    keys = ("visits", "distances", "waits", "loads", "bytes")
    row = Counter(dict(zip(keys, metrics(code, schedule, visits), strict=True)))
    for op in ("IMAD", "IMAD.HI", "IADD3", "SHF.R.S32.HI"):
        row[op] = ops[op]+ops[op+".U32"]
    row["IMAD.WIDE"] = sum(n for op, n in ops.items() if op.startswith("IMAD.WIDE"))
    row["bias"] = sum("0x20000000" in code[i] for i in visits)
    row["addresses"] = sum("c[0x0][0x160]" in code[i] for i in visits)
    row["local"] = sum(n for op, n in ops.items() if op.startswith(("LDL", "STL")))
    return row


def analyze(folder, kernels=None):
    """Optionally accept the matched listings already returned by verified(folder)."""
    if kernels is None:
        kernels = instructions((folder/"assembly.txt").read_text(), False)
        assert kernels == instructions((folder/"second.txt").read_text(), True)
    schedules = controls(folder, kernels)
    name, = [key for key in kernels if "6middle" in key]
    code = kernels[name]
    shape, visits = paths(code)
    bases = data_addresses(code)
    usage = resources(folder, name)
    profiles = {key: profile(code, schedules[name], route) for key, route in visits.items()}
    assert all(row["addresses"] == sum(bases) for row in profiles.values())
    totals = Counter()
    for key, count in GROUPS.items():
        totals.update({item: n*PER_FIELD*count for item, n in profiles[key].items()})
    assert totals["local"] == 0 or any(usage[2:])
    return usage, shape, profiles, totals


def audit(folders):
    for folder in folders:
        usage, shape, profiles, totals = analyze(folder)
        print(folder.name, "registers, blocks, stack, local, spills", usage, "field branch PCs", shape)
        for group, row in profiles.items():
            print(group, dict(row))
        print("Middle", totals["visits"], "saved", MIDDLE-totals["visits"],
              "encoded distance", totals["distances"], "wait masks", totals["waits"])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all native checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("folders", type=Path, nargs="+")
    audit(parser.parse_args().folders)
