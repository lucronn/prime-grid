"""Check generated sources, native T4 schedules and both shuffle paths."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import re
from unittest.mock import patch

import gfn_skip_root_stalls as native
from gfn_skip_counts import instructions, opcode
from gfn_skip_root_summary import ROUTES, barriers, fixed, placement_limits, savings
from gfn_skip_slope_counts import target
from gfn_skip_wings import PINS, sources


CUBINS = {
    "combined_one": "dc6b1f18d8792d34477b413f2b8ed6cbe23b07f6114ec209e2696d92260d42aa",
    "combined_four": "c22b4b1eaef87f1831f72c0a7897f06ec0430d339e8b18bf3b56967cf68093f8",
    "wings_one": "6aee054df567ac6fd437b1c63c4c65d2cfceb9cb31a1df121e87ef09d2101579",
    "wings_four": "046cf2bfa48e4766151106461bb822180fb37ef94c62818f576e19f931ebc483",
}
CHECK_CARRY = native.carry_corrections


def carry_helper(code, start, stop, end):
    # The new return helper clears its high link word with MOV. Test this
    # exact encoding and reuse the prior ABI checks on equivalent syntax.
    shuffle, sync = [i for i in range(start, stop) if opcode(code[i]) == "BRA.CONV"]
    pc = target(code[shuffle+2])
    assert shuffle < sync and code[pc] == "MOV R21, 0x0"
    validation = code.copy()
    validation[pc] = "IMAD.MOV.U32 R21, RZ, RZ, 0x0"
    return CHECK_CARRY(validation, start, stop, end)


def column_helper(code, end, *, registers=(8, 44, 13, 10, 11)):
    """Symbolically compare the ordered source/destination pairs at each fork."""
    calls = [target(line) for line in code[end:] if opcode(line) == "CALL.REL.NOINC"]
    assert len(calls) == 24 and len(set(calls)) == 1
    pc = calls[0]
    link, mask, src, offset, clamp = registers
    assert pc > end and code[pc:pc+4] == [
        f"IMAD.MOV.U32 R{link+1}, RZ, RZ, 0x0", f"WARPSYNC R{mask}",
        f"SHFL.BFLY PT, R{mask}, R{src}, R{offset}, R{clamp}", f"RET.REL.NODEC R{link} 0x0",
    ]
    forks = [i for i in range(end) if opcode(code[i]) == "BRA.DIV"]
    assert len(forks) == 3
    for fork in forks:
        direct = {}
        for line in code[fork+1:fork+9]:
            match = re.fullmatch(r"SHFL\.BFLY PT, (R\d+), (R\d+), 0x10, 0x1f", line)
            assert match and match[2] not in direct
            direct[match[1]] = ("shuffled", match[2])
        assert len(direct) == 8
        state = {f"R{k}": f"R{k}" for k in range(64)}
        alternate = target(code[fork])
        n = 0
        while opcode(code[alternate]) != "BRA":
            line = code[alternate]
            if opcode(line) == "CALL.REL.NOINC":
                assert target(line) == pc and state[f"R{link}"] == hex(16*(alternate+1))
                assert state[f"R{offset}"] == "0x10" and state[f"R{clamp}"] == "0x1f"
                assert state[f"R{mask}"] in ("0xffffffff", "-0x1")
                state[f"R{link+1}"] = "0x0"
                state[f"R{mask}"] = ("shuffled", state[f"R{src}"])
                n += 1
            else:
                move = re.fullmatch(r"(?:MOV (R\d+), |IMAD\.MOV\.U32 (R\d+), RZ, RZ, )(\S+)", line)
                assert move, line
                state[move[1] or move[2]] = state.get(move[3], move[3])
            alternate += 1
        assert n == 8 and target(code[alternate]) == fork+9
        assert all(state[reg] == value for reg, value in direct.items())


def audit(folder):
    arm, point = folder.name.split("_")
    for name, source in sources(arm, point).items():
        assert (folder/name).read_bytes() == source.encode(), name
    assert sha256((folder/"square.cubin").read_bytes()).hexdigest() == CUBINS[folder.name]
    standalone = {}
    kernels = instructions((folder/"assembly.txt").read_text(), False)
    for name, code in kernels.items():
        if "7columns" in name:
            path = code[:code.index("EXIT")+1]
            assert not any(opcode(line).startswith(("BRA", "JMP", "CALL", "RET")) for line in path)
            assert sum(opcode(line) == "SEL" for line in path) == (24 if arm == "combined" else 0)
            standalone["inverse" if "ILb1E" in name else "forward"] = len(path)
    assert len(standalone) == 2
    print(folder.name, standalone)
    if arm == "combined":
        return native.analyze(folder), barriers(folder)
    with patch.multiple(native, column_helper=column_helper, carry_corrections=carry_helper):
        return native.analyze(folder), barriers(folder)


def compare(folder):
    for point in PINS:
        control, old_syncs = audit(folder/("combined_"+point))
        revised, new_syncs = audit(folder/("wings_"+point))
        assert old_syncs == new_syncs
        for m in (1, 3):
            before, after = control[m], revised[m]
            print(point, m, before.direct.issue, after.direct.issue)
            for route in ROUTES:
                for metric in ("issue", "stalls"):
                    x, y = [getattr(getattr(p, route), metric) for p in (before, after)]
                    a, b = x.visits()[1], y.visits()[1]
                    print(route, metric, a, b, round(savings(a, b), 7), fixed(x, y))
            for metric in ("loads", "bytes_per_lane", "waits"):
                print(metric, *(getattr(p.direct, metric).visits()[1] for p in (before, after)))
            placement_limits(before, after)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable audit checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    compare(cli.parse_args().folder)
