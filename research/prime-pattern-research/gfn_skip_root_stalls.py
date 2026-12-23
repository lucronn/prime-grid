"""Inspect sm_75 issue counts and encoded stall distances in compact-row kernels.

Each directory is one standalone five-kernel build from gfn_direct_sass.build.
Use analyze(folder)[1] or [3] for the two multipliers. The stall sum describes
one warp's static schedule. Other warps can fill these gaps, and dynamic memory,
scoreboard, grid wait and dependency latencies are outside this sensitivity.
"""

from argparse import ArgumentParser
from dataclasses import dataclass
from functools import cache
from pathlib import Path
import re

from gfn_floor_placement import ROLES, assignments
from gfn_skip_counts import opcode, verified
from gfn_skip_placement import Costs
from gfn_skip_slope_counts import peak, target


LOAD_BYTES = {"LDG.E.SYS": 4, "LDG.E.U8.SYS": 1, "LDG.E.U16.SYS": 2,
              "LDG.E.64.SYS": 8, "LDG.E.128.SYS": 16,
              "LDG.E.CONSTANT.SYS": 4, "LDG.E.U16.CONSTANT.SYS": 2,
              "LDG.E.64.CONSTANT.SYS": 8, "LDG.E.128.CONSTANT.SYS": 16,
              "LDG.E.U.128.CONSTANT.SYS": 16}


@dataclass(frozen=True)
class Profile:
    issue: Costs
    stalls: Costs
    waits: Costs
    loads: Costs
    bytes_per_lane: Costs


@dataclass(frozen=True)
class Paths:
    direct: Profile
    carry_fallback: Profile
    column_fallback: Profile
    both_fallback: Profile


def controls(folder, kernels, *, binary="square.cubin", listing="assembly.txt"):
    """Bind the high 64-bit scheduler fields to the bytes of each actual function."""
    image = (folder/binary).read_bytes()
    schedules = {}
    for block in (folder/listing).read_text().split("Function : ")[1:]:
        name = block.split()[0]
        words = [int(word, 16) for word in re.findall(r"/\* 0x([0-9a-f]{16}) \*/", block)]
        if len(words) != 2*len(kernels[name]):
            raise ValueError("missing sm_75 instruction words for "+name)
        data = b"".join(w.to_bytes(8, "little") for w in words)
        if image.count(data) != 1:
            raise ValueError("instruction words disagree with square.cubin for "+name)
        # Turing bits 105:108 encode the fixed issue distance. Bits 116:121
        # select dependency barriers. A nonempty mask counts as one wait site.
        schedules[name] = [(word >> 41 & 15, word >> 52 & 63) for word in words[1::2]]
    return schedules


def walk(code, start, stop, fallback):
    """Trace a single chosen path, including calls to out-of-line warp helpers."""
    pc = start
    visited, returns = [], []
    while pc != stop:
        if not 0 <= pc < len(code) or len(visited) >= 2*len(code):
            raise ValueError("unexpected jump or cycle in role")
        visited.append(pc)
        line = code[pc]
        op = opcode(line)
        if op in ("BRA.DIV", "BRA.CONV"):
            jump = fallback if op == "BRA.DIV" else not fallback
            pc = target(line) if jump else pc+1
        elif op == "BRA" and not line.startswith("@"):
            pc = target(line)
        elif op == "CALL.REL.NOINC":
            link = re.fullmatch(r"MOV (R[0-9]+), "+hex(16*(pc+1)), code[pc-1])
            if not link:
                raise ValueError("incorrect helper return address")
            returns.append((pc+1, link[1]))
            pc = target(line)
        elif op == "RET.REL.NODEC":
            if not returns:
                raise ValueError("return without a matching helper call")
            pc, link = returns.pop()
            if line != f"RET.REL.NODEC {link} 0x0":
                raise ValueError("incorrect helper link register")
        elif op.startswith(("BRA", "BRX", "JMP", "RET", "CALL", "EXIT", "BSYNC", "BSSY")):
            raise ValueError("unsupported control flow in role: "+line)
        else:
            pc += 1
    if returns:
        raise ValueError("role execution ended inside helper")
    return visited


def carry_corrections(code, start, stop, end):
    """Confirm both helper ABIs and the optional move back to the inline destination."""
    shuffle, sync = [i for i in range(start, stop) if opcode(code[i]) == "BRA.CONV"]
    inline = target(code[shuffle])
    assert inline in (shuffle+4, shuffle+5)
    assert code[inline-1] == "BRA "+hex(16*(inline+1))
    call = shuffle+2
    assert opcode(code[call]) == "CALL.REL.NOINC"
    helper = target(code[call])
    assert end < helper and code[helper+1] == "WARPSYNC 0xffffffff"
    link = int(code[call-1].split()[1].strip("R,"))
    assert code[helper] == f"IMAD.MOV.U32 R{link+1}, RZ, RZ, 0x0"
    assert opcode(code[helper+3]) == "RET.REL.NODEC"
    pattern = r"SHFL\.IDX PT, (R[0-9]+), (R[0-9]+, R[0-9]+, 0x1f)"
    direct = re.fullmatch(pattern, code[inline])
    slow = re.fullmatch(pattern, code[helper+2])
    assert direct and slow and direct[2] == slow[2]
    copy = inline == shuffle+5
    if copy:
        # Some parity builds reuse the link register for the inline result.
        assert code[call+1] == f"IMAD.MOV.U32 {direct[1]}, RZ, RZ, {slow[1]}"
    else:
        assert direct[1] == slow[1]

    assert target(code[sync]) == sync+4 and opcode(code[sync+3]) == "CALL.REL.NOINC"
    helper = target(code[sync+3])
    assert end < helper and opcode(code[helper+2]) == "RET.REL.NODEC"
    link = int(code[sync+2].split()[1].strip("R,"))
    mask = f"R{link+1}"
    assert code[helper:helper+2] == [f"WARPSYNC {mask}", f"MOV {mask}, 0x0"]
    assert code[sync+1] in (f"IMAD.MOV.U32 {mask}, RZ, RZ, -0x1", f"MOV {mask}, 0xffffffff")
    # Direct skips both fallback sequences. The alternate traverses both helpers
    # (4 + 3 sites) and branches over the one inline shuffle.
    return -6-int(copy), 6


def column_helper(code, end):
    """Validate all 24 alternate calls and their common full-warp shuffle body."""
    helpers = [target(line) for line in code[end:] if opcode(line) == "CALL.REL.NOINC"]
    assert len(helpers) == 24 and len(set(helpers)) == 1
    pc = helpers[0]
    assert pc > end
    assert code[pc:pc+4] == [
        "MOV R15, 0x0", "WARPSYNC R19", "SHFL.BFLY PT, R16, R16, R17, R18", "RET.REL.NODEC R14 0x0"
    ]


def role_paths(code):
    """Recover the three column targets and trace all regular warp paths."""
    # Locate the dispatch relative to the reconvergence marker, since a root
    # change can move the controls and the bodies to other program addresses.
    end, = [i for i, line in enumerate(code) if opcode(line) == "BSYNC" and i > len(code)//2]
    entry, = [i+1 for i, line in enumerate(code) if opcode(line) == "BSSY" and target(line) == end+1]
    assert all(opcode(code[entry+k]) == "BRA" for k in (0, 3, 5))
    dispatch = target(code[entry])
    carry = target(code[entry+5])
    assert target(code[entry+3]) == end
    branches = [i for i in range(dispatch, dispatch+32) if opcode(code[i]) == "BRA"]
    inverse, held, leave = (target(code[i]) for i in branches)
    forward = branches[-1]+1
    assert entry < carry < dispatch < forward < held < inverse < end == leave
    assert all(code[i-1] == "BRA "+hex(16*end) for i in (dispatch, held, inverse))
    column_helper(code, end)
    fees = [range(dispatch, i+1) for i in reversed(branches)]
    routes = {}
    for fallback in (False, True):
        paths = [walk(code, start, end, fallback) for start in (carry, forward, held, inverse)]
        for path in paths[1:]:
            ops = [opcode(code[i]) for i in path]
            assert ops.count("BRA.DIV") == ops.count("BAR.SYNC") == 1
            assert ops.count("SHFL.BFLY") == 8
            assert ops.count("CALL.REL.NOINC") == 8*int(fallback)
        routes[fallback] = paths
    corrections = carry_corrections(code, carry, dispatch, end)
    for fallback, adjustment in zip((False, True), corrections, strict=True):
        assert len(routes[fallback][0]) == dispatch-carry+adjustment
    return fees, routes


def metrics(code, schedule, pcs):
    """Count predicated sites and logical global read bytes before coalescing."""
    stalls = waits = loads = size = 0
    for pc in pcs:
        stall, mask = schedule[pc]
        stalls += stall
        waits += bool(mask)
        op = opcode(code[pc])
        if op.startswith("LDG."):
            loads += 1
            size += LOAD_BYTES[op]
    return len(pcs), stalls, waits, loads, size


def analyze(folder):
    """Return profiles keyed by multiplier. Preserve the existing disassembly checks."""
    if not __debug__:
        raise RuntimeError("enable native checks")
    folder = Path(folder)
    kernels = verified(folder)
    schedules = controls(folder, kernels)
    middle, = [name for name in kernels if "6middle" in name]
    body = kernels[middle]
    exit_pc = body.index("EXIT")
    mid_path = walk(body, 0, exit_pc, False)+[exit_pc]
    mid = metrics(body, schedules[middle], mid_path)
    profiles = {}
    for a in (1, 3):
        name, = [name for name in kernels if f"8pipelineILi{a}E" in name]
        code, schedule = kernels[name], schedules[name]
        fees, routes = role_paths(code)
        dispatch = [metrics(code, schedule, p) for p in fees]
        direct = [metrics(code, schedule, p) for p in routes[False]]
        slow = [metrics(code, schedule, p) for p in routes[True]]

        def profile(carry, columns):
            rows = [carry, *columns, mid, *dispatch]
            return Profile(*(Costs(*values[:5], values[5:]) for values in zip(*rows, strict=True)))

        profiles[a] = Paths(profile(direct[0], direct[1:]), profile(slow[0], direct[1:]),
                            profile(direct[0], slow[1:]), profile(slow[0], slow[1:]))
    return profiles


@cache
def supports():
    placements = {tuple(pair for pair, n in zip(ROLES, row, strict=True) if n)
                  for row in assignments()}
    assert len(placements) == 352
    return tuple(sorted(placements))


def exposure(cost):
    """Internal launch including middle and idle dispatch, excluding common grid work.

    The peak proxy charges the maximum resident pair in each epoch across 40
    SMs. Allow zero to one extra carry warp at bootstrap. IC minus FF indicates
    which pair binds on a placement with 22 IC, 10 FC, 4 FF and 4 F singles
    when inverse costs at least as much as forward.
    """
    f, _, i = cost.dispatch
    gap = cost.inverse+i+cost.carry-2*(cost.forward+f)
    low = min(peak(p, cost, 0, False) for p in supports())
    high = max(peak(p, cost, 0, True) for p in supports())
    return cost.visits()[1], low, high, gap


def report(folder):
    for a, paths in analyze(folder).items():
        print(folder.name, "multiplier", a, "carry forward held inverse middle and dispatch F H I")
        for metric, weights in vars(paths.direct).items():
            print(metric, *weights[:5], *weights.dispatch)
        print("Carry and column fallback deltas C F H I")
        for metric in ("issue", "stalls"):
            fast = getattr(paths.direct, metric)
            slow = getattr(paths.both_fallback, metric)
            print(metric, *(new-old for old, new in zip(fast[:4], slow[:4], strict=True)))
        print("Internal work including dispatch, min peak, max peak, steady IC−FF")
        for name, case in vars(paths).items():
            print(name, "issue", *exposure(case.issue), "stalls", *exposure(case.stalls))


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("folders", nargs="+", type=Path)
    for folder in cli.parse_args().folders:
        report(folder)
