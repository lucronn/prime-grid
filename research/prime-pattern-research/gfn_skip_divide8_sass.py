"""Compare executed standalone transform arms from the two sm_75 disassemblies."""

from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
import re

import gfn_skip_divide8_native as native
from gfn_skip_counts import MIDDLE, opcode, verified
from gfn_skip_root_stalls import controls, metrics
from gfn_skip_slope_counts import target


PER_FIELD = MIDDLE//len(native.FIELDS)
GROUPS = {"S": len(native.FIRST), "T": len(native.FIELDS)-len(native.FIRST)}


def occupancy(folder, name):
    """Turing register allocation rounds to 256 registers per warp."""
    report = (folder/"resource.txt").read_text()
    row = re.search(rf"Function {name}:\s+REG:(\d+) STACK:0 SHARED:(\d+) LOCAL:0", report)
    regs, shared = map(int, row.groups())
    threads = 256 if "6middle" in name else 512
    allocated = ((regs+7)//8)*8*threads
    blocks = min(1024//threads, 65536//allocated, 65536//shared)
    assert blocks == (3 if threads == 256 else 2)
    return regs, allocated, blocks, blocks*threads//32


def trace(code, phase, scaled, first):
    """Resolve the field predicate. Reject loops, new exits and other control flow."""
    stop = code.index("EXIT")
    branches = [(i, op) for i, op in enumerate(code[:stop])
                if opcode(op).startswith(("BRA", "JMP", "CALL", "RET", "BRX", "BSSY", "BSYNC", "EXIT"))]
    expected = []
    if scaled and phase == "middle":
        assert code[31] == "LDG.E.64.SYS R54, [R58]"
        assert code[845] == "ISETP.GT.AND P0, PT, R54, 0x41080000, PT"
        assert not any(" P0," in line for line in code[846:875])
        expected = [(875, "@P0 BRA 0x3870"), (902, "BRA 0x3c60")]
    elif scaled and phase == "forward" and code[63] == "@!P0 BRA 0x5d0":
        assert code[16] == "LDG.E.SYS R36, [R32]"
        assert code[58] == "ISETP.GT.AND P0, PT, R36, 0x41080000, PT"
        assert not any(" P0," in line for line in code[59:63])
        expected = [(63, "@!P0 BRA 0x5d0")]
    elif scaled and phase == "forward" and code[62] == "@!P0 BRA 0x5c0":
        assert code[18] == "LDG.E.SYS R42, [R34]"
        assert code[60] == "ISETP.GT.AND P0, PT, R42, 0x41080000, PT"
        assert " P0," not in code[61]
        expected = [(62, "@!P0 BRA 0x5c0")]
    elif scaled and phase == "forward":
        assert code[34] == "LDG.E.SYS R0, [R32]"
        assert code[89] == "ISETP.GT.AND P0, PT, R0, 0x41080000, PT"
        expected = [(90, "@!P0 BRA 0x780")]
    assert branches == expected
    assert [line for line in code[:stop] if line.startswith("@")] == [op for _,op in expected if op.startswith("@")]
    visits = []
    pc = 0
    while pc <= stop:
        visits.append(pc)
        op = code[pc]
        take = not op.startswith("@") or (op.startswith("@P0") == first)
        next_pc = target(op) if opcode(op) == "BRA" and take else pc+1
        assert pc < next_pc <= stop+1
        pc = next_pc
    assert visits[-1] == stop
    return visits


def profile(code, schedule, phase, scaled, first):
    visits = trace(code, phase, scaled, first)
    ops = Counter(opcode(code[i]) for i in visits)
    assert ops["BAR.SYNC"] == (2 if phase == "middle" else 1)
    assert ops["STG.E.SYS"] == 16 and ops["SHFL.BFLY"] == (0 if phase == "middle" else 8)
    assert not any(op.startswith(("LDL", "STL")) for op in ops)
    if scaled and phase == "middle":
        assert (905 in visits) == first and code[905] == "LDG.E.64.SYS R16, [R16+0x2b3380]"
    if scaled and phase == "forward":
        assert (95 in visits) == first and code[95].endswith("[R10+0x442a0]")
        assert code[31].endswith("[R8+0x442a8]")
    if not scaled and phase == "forward":
        assert code[358:360] == ["LDG.E.128.SYS R28, [R44+0x800]", "LDG.E.SYS R2, [R44+0x80c]"]
    if scaled and phase == "inverse":
        assert code[306].endswith("[R44+0x443a0]") and code[310].endswith("[R44+0x443a8]")
    keys = ("issue", "stalls", "waits", "loads", "bytes")
    values = metrics(code, schedule, visits)
    row = Counter(dict(zip(keys, values, strict=True)))
    for op in ("IMAD", "IMAD.HI", "IMAD.WIDE"):
        row[op] = ops[op]+ops[op+".U32"]
    return row


def pipeline_columns(code):
    """Locate only the three scaled column ranges in the cooperative kernel."""
    start = target(code[88])
    indices = [i for i in range(start, start+24) if opcode(code[i]) == "BRA"]
    inverse, held, end = (target(code[i]) for i in indices)
    forward = indices[-1]+1
    assert (start, forward, held, inverse, end) == (865, 878, 1566, 2216, 2881)
    assert code[928] == "ISETP.GE.AND P0, PT, R33, 0x41080001, PT"
    assert [(i, code[i]) for i in range(forward, end) if opcode(code[i]).startswith("BRA")] == [
        (934, "@!P0 BRA 0x3c10"), (1029, "BRA.DIV 0xb4c0"), (1565, "BRA 0xb410"),
        (2095, "@!PT BRA 0xb850"), (2215, "BRA 0xb410"), (2761, "@!PT BRA 0xbbc0")]
    assert opcode(code[end]) == "BSYNC"
    skip = target(code[934])-935
    return held-forward, held-forward-skip, inverse-held, end-inverse


def audit(folder, scaled, point):
    reference = native.sources(point) if scaled else native.wings.sources("wings", point)
    for header in (native.rounded.LAYOUT, native.rounded.ARITHMETIC, "gfn_dither_ntt.h"):
        assert (folder/header).read_text() == reference[header]
    kernels = verified(folder)
    schedules = controls(folder, kernels)
    records = {}
    for name, code in kernels.items():
        if "pipeline" in name:
            if scaled:
                assert pipeline_columns(code) == (688, 662, 650, 665)
            continue
        phase = "middle" if "6middle" in name else ("inverse" if "ILb1E" in name else "forward")
        print(phase, "regs, allocated, blocks, warps", *occupancy(folder, name))
        for group in GROUPS:
            row = profile(code, schedules[name], phase, scaled, group == "S")
            records[phase, group] = row
            if scaled or group == "S":
                print(group if scaled else "both", *row.values())
    assert len(records) == 6
    return records


def total(records, phases):
    totals = Counter()
    for (phase, group), counts in records.items():
        if phase in phases:
            for key, value in counts.items():
                totals[key] += value*GROUPS[group]*PER_FIELD
    totals["bytes"] *= 32
    return totals


def sectors():
    """Count 32-byte sectors per individual outer-root instruction."""
    old = [lane//16 for lane in range(32)]
    new = [8*h+lane%8 for lane, h in enumerate(old)]

    def touched(indices, stride, offset):
        return len({(stride*i+offset)//32 for i in indices})

    assert touched(old, 8, 0) == touched(old, 16, 0) == 1
    assert touched(new, 16, 0) == touched(new, 16, 8) == 8
    assert touched(range(32), 8, 0) == 8


def compare(root):
    assert PER_FIELD == 4096 and min(native.FIRST) == 0x41080001
    assert [q for q in native.FIELDS if q > 0x41080000] == list(native.FIRST)
    sectors()
    print("Issue, encoded stalls, waits, loads, bytes/lane, IMAD, high, wide")
    arms = []
    for label in ("wings", "scaled"):
        one, four = [audit(root/f"{label}_{point}", label=="scaled", point) for point in native.wings.PINS]
        assert one == four
        arms.append(one)
    for phases in (("forward",), ("middle",), ("inverse",), ("forward", "middle", "inverse")):
        old, new = (total(records, phases) for records in arms)
        print("+".join(phases), dict(old), dict(new), "change %", 100*(new["issue"]/old["issue"]-1))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable native replay assertions")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("compiled", type=Path)
    compare(cli.parse_args().compiled)
