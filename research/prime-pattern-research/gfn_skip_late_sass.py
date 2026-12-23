"""Replay the sm_75 ordinary transform with degree weights at depth nine."""

from argparse import ArgumentParser
from collections import Counter
from pathlib import Path

import gfn_skip_divide8_sass as prior
from gfn_skip_counts import instructions, opcode, verified
from gfn_skip_root_stalls import controls, metrics
from gfn_skip_slope_counts import target


def trace(code, phase, first):
    """List visited instruction PCs, including EXIT. First means the six S fields."""
    if phase in ("forward", "inverse"):
        return prior.trace(code, phase, False, first)
    if phase != "middle":
        raise ValueError(phase)
    stop = code.index("EXIT")
    assert stop == 1546
    assert code[31] == "LDG.E.64.SYS R54, [R56]"
    assert code[860] == "ISETP.GT.AND P0, PT, R54, 0x41080000, PT"
    assert not any(" P0," in line for line in code[861:888])
    branches = [(i, line) for i, line in enumerate(code[:stop]) if line.startswith("@") or
                opcode(line).startswith(("BRA", "JMP", "CALL", "RET", "BRX", "BSSY", "BSYNC", "EXIT"))]
    assert branches == [(888, "@P0 BRA 0x3940"), (915, "BRA 0x3d30")]
    branch = 888 if first else 915
    visits = list(range(branch+1))+list(range(target(code[branch]), stop+1))
    assert (918 in visits) == first
    return visits


def profile(code, schedule, phase, first):
    pcs = trace(code, phase, first)
    ops = Counter(opcode(code[pc]) for pc in pcs)
    assert ops["BAR.SYNC"] == (2 if phase == "middle" else 1)
    assert ops["SHFL.BFLY"] == (0 if phase == "middle" else 8)
    assert ops["STG.E.SYS"] == 16 and not any(op.startswith(("LDL", "STL")) for op in ops)
    if phase == "middle":
        assert code[52] == "LDG.E.128.SYS R12, [R12+0x34260]"
        assert code[348:350] == ["LDG.E.SYS R55, [R62+0x8000c]", "LDG.E.128.SYS R36, [R62+0x80000]"]
        assert code[918] == "LDG.E.64.SYS R14, [R14+0x2b3380]"
    elif phase == "forward":
        assert code[358:360] == ["LDG.E.128.SYS R28, [R44+0x800]", "LDG.E.SYS R2, [R44+0x80c]"]
    keys = ("issue", "stalls", "waits", "loads", "bytes")
    result = Counter(dict(zip(keys, metrics(code, schedule, pcs), strict=True)))
    for op in ("IMAD", "IMAD.HI", "IMAD.WIDE"):
        result[op] = ops[op]+ops[op+".U32"]
    return result


def audit(root, arm, point):
    from gfn_skip_front import sources

    folder = root/f"{arm}_{point}"
    reference = sources(arm, point)
    assert all((folder/name).read_text() == text for name, text in reference.items())
    if arm == "control":
        # The packed comparison's cooperative pipeline spills. Its three
        # standalone kernels are separate entries with their own reports.
        kernels = instructions((folder/"assembly.txt").read_text(), False)
        assert kernels == instructions((folder/"second.txt").read_text(), True)
    else:
        kernels = verified(folder)
    schedules = controls(folder, kernels)
    records = {}
    for name, code in kernels.items():
        if "pipeline" in name:
            continue
        phase = "middle" if "6middle" in name else ("inverse" if "ILb1E" in name else "forward")
        regs, _, blocks, warps = prior.occupancy(folder, name)
        report = (folder/"compiler.txt").read_text().split("Compiling entry function '")
        entry, = [s for s in report if s.startswith(name+"' for 'sm_75'")]
        assert "0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads" in entry
        assert f"Used {regs} registers" in entry
        assert f"{17408 if phase == 'middle' else 32768} bytes smem" in entry
        print(phase, "regs, blocks, warps", regs, blocks, warps)
        for group in prior.GROUPS:
            if arm == "late":
                row = profile(code, schedules[name], phase, group == "S")
            else:
                row = prior.profile(code, schedules[name], phase, arm == "front", group == "S")
            records[phase, group] = row
            if point == "one":
                print(group, *row.values())
    assert len(records) == 6
    return records


def compare(root):
    print("Issue, encoded distances, waits, loads, bytes per lane, IMAD, high, wide")
    assert min(prior.native.FIRST) == 0x41080001
    assert [q for q in prior.native.FIELDS if q > 0x41080000] == list(prior.native.FIRST)
    for arm in ("control", "front", "late"):
        one, four = (audit(root, arm, point) for point in ("one", "four"))
        assert one == four
        for phases in (("middle",), ("forward", "middle", "inverse")):
            print(arm, "+".join(phases), dict(prior.total(one, phases)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable native checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("built", type=Path)
    compare(cli.parse_args().built)
