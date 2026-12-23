"""Reconcile two T4 disassemblers and price the actual rotated warp paths.

One successful grid poll is charged per block per rendezvous. The last column
is the LDG width times 32, including inactive lanes, before any coalescing.
Neither the encoded issue distances nor these reads measure elapsed time.
"""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from hashlib import sha256
from pathlib import Path
import re
from struct import pack

from gfn_discovery import MIXED, PLAIN
from gfn_discovery_direct_paths import roles, visit
from gfn_discovery_parity_work import EXIT_BLOCKS, paths, schedule
from gfn_discovery_rotated_carry import FIXED, VARIABLE
from gfn_discovery_rotated_native import cases, stage
from gfn_discovery_shift_order import schedule as check_order, words
from gfn_discovery_signed_traffic import protocol
from gfn_skip_counts import MIDDLE, instructions, opcode
from gfn_skip_root_stalls import controls, metrics


IMAGES = {
    "reference": "cdc6deec3f5fcc5f1d34419cb27d3f26c8aa92e94579600007e5f60f1bae16ff",
    "front_low": "001f9f824f5dbfe27166c4d24967d1d32c6e3383a437f3f372bf01e1382ef6de",
    "front_high": "f89305e3ea63f2ee7d1f535dbfde697f59b151f6489a0b52479bf6c002bbb98d",
    "wings_low": "25b0668c759bfcab90c17d04a34ece651b0daa19fc2f90b98fceec1c9d21ee3f",
    "wings_high": "c6cb3fbd9fd286a7ffd7251d04a7ec88d62631dfe5282610d1a25e3bd8cafd2c",
}
# Threads, static shared bytes, dynamic shared bytes, minimum resident blocks.
SHAPES = {"pipeline": (1024, 0, 65536, 1), "columns": (512, 32768, 0, 2),
          "middle": (256, 17408, 0, 3), "direct_exit": (256, 7168, 0, 2)}
WARPS = {"S": MIDDLE*5//11, "T": MIDDLE*6//11}


def resources(folder, code):
    log = (folder/"compiler.txt").read_text()
    report = (folder/"resource.txt").read_text()
    assert "CONSTANT[3]:24320" in report
    registers = {}
    for symbol in code:
        shape, = [key for key in SHAPES if key in symbol]
        threads, shared, dynamic, required = SHAPES[shape]
        entry, = [s for s in log.split("Compiling entry function '") if s.startswith(symbol+"' for 'sm_75'")]
        assert "0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads" in entry
        row = re.search(rf"Function {symbol}:\s+REG:(\d+) STACK:(\d+) SHARED:(\d+) LOCAL:(\d+)", report)
        reg, stack, used, local = map(int, row.groups())
        assert stack == local == 0 and used == shared and f"Used {reg} registers" in entry
        assert re.findall(r"(\d+) bytes smem", entry) == ([str(shared)] if shared else [])
        rounded = (reg+7)//8*8
        assert min(1024//threads, 65536//(threads*rounded), 65536//(shared+dynamic)) >= required
        registers.setdefault(shape, []).append(reg)
    assert {key: len(vals) for key, vals in registers.items()} == {
        "direct_exit": 2, "columns": 2, "pipeline": 2, "middle": 1}
    print(folder.name, "registers", registers)


def dispatch(folder, binary):
    with redirect_stdout(None):
        epochs = words((folder/"gfn_aligned_octet_dispatch.inc").read_text())
    check_order(epochs)
    payload = b"".join(pack("<152I", *row, *([0]*10)) for row in zip(*epochs, strict=True))
    assert binary.count(payload) == 1
    counts = schedule(folder)
    counts["seed"], remainder = divmod(counts.pop("B"), 16)
    assert remainder == 0
    counts["skip"] = 15*counts["seed"]
    for action, role in enumerate(("F", "I"), start=1):
        fields = Counter((w >> 4) & 15 for row in epochs for w in row if w & 3 == action)
        assert fields == {i: 256 for i in range(11)}
        assert counts.pop(role) == MIDDLE
        for group, count in WARPS.items():
            counts[role+group] = count
    return counts


def total(*weighted):
    return tuple(sum(count*row[i] for count, row in weighted) for i in range(5))


def cost(code, timing, pcs):
    visits, spacing, waits, loads, width = metrics(code, timing, pcs)
    return visits, spacing, waits, loads, 32*width


def field_branches(code, expected):
    # The two field groups are uniform across each warp. Only S jumps.
    cutoff = max(VARIABLE)+1
    assert cutoff <= min(FIXED)
    tests = [s for s in code if s.startswith("ISETP.GE.AND ") and f", {hex(cutoff)}, PT" in s]
    assert len(tests) == len(expected)
    for condition, pc in zip(tests, expected, strict=True):
        predicate = condition.split()[1].rstrip(",")
        assert code.index(condition) < pc and code[pc].startswith(f"@!{predicate} BRA ")


def pipeline(code, timing, counts, mode):
    front = mode == "front"
    field_branches(code, [1226, 1437] if front else [])
    regular = roles(code, False, variable=False if front else None)
    rotated = roles(code, False, variable=True) if front else regular
    for key in regular:
        if key not in ("I", "F"):
            assert regular[key] == rotated[key]
    costs = {key: cost(code, timing, pcs) for key, pcs in regular.items() if key not in ("F", "I")}
    for role in ("I", "F"):
        for group, trace in (("S", rotated), ("T", regular)):
            costs[role+group] = cost(code, timing, trace[role])
    assert costs.keys() == counts.keys()
    first_branch = next(i for i, line in enumerate(code) if opcode(line) == "BRA")
    assert first_branch in (9, 10, 13)
    memory, poll = protocol(code, timing, offset=first_branch-9)
    assert poll == (548, 2211, 71) and not any(op.startswith("LDG.") for op in memory)
    return total((141*40, (*poll, 0, 0)), *((counts[k], v) for k, v in costs.items()))


def standalone(code, timing, role, mode):
    end = code.index("EXIT")
    forks = [i for i, s in enumerate(code[:end]) if s.startswith("@") and opcode(s) == "BRA"]
    ordinary_jumps = False
    if role == "middle" and mode != "reference":
        branch, = forks
        ordinary_jumps = not code[branch].startswith("@!")
    elif role != "middle" and mode == "front":
        assert forks == ([559] if role == "I" else [57])
    else:
        assert not forks
    if ordinary_jumps:
        cutoff = max(VARIABLE)
        test, = [s for s in code[:branch] if s.startswith("ISETP.GT.AND ") and f", {hex(cutoff)}, PT" in s]
        predicate = test.split()[1].rstrip(",")
        assert cutoff < min(FIXED) and code[branch].startswith(f"@{predicate} BRA ")
    else:
        field_branches(code, forks)
    s = cost(code, timing, visit(code, 0, end, [] if ordinary_jumps else forks)+[end])
    t = cost(code, timing, visit(code, 0, end, forks if ordinary_jumps else [])+[end])
    if role == "middle":
        print(mode, "middle S and T per warp", s, t)
    return total((WARPS["S"], s), (WARPS["T"], t))


def exit_cost(code, timing):
    with redirect_stdout(None):
        checked = paths(code, timing)
    full = cost(code, timing, range(code.index("EXIT")+1))
    short = cost(code, timing, range(code.index("@P0 EXIT")+1))
    result = total((8*EXIT_BLOCKS-3, full), (3, short))
    assert result[:3] == checked
    return result


def inspect(folder, mode, *, expected_hash=None):
    binary = (folder/"square.cubin").read_bytes()
    pin = IMAGES[folder.name] if expected_hash is None else expected_hash
    assert sha256(binary).hexdigest() == pin
    counts = dispatch(folder, binary)
    code = instructions((folder/"assembly.txt").read_text(), False, kernel_count=7)
    assert code == instructions((folder/"second.txt").read_text(), True, kernel_count=7)
    times = controls(folder, code)
    resources(folder, code)
    result = {}
    for symbol, body in code.items():
        timing = times[symbol]
        if "pipeline" in symbol:
            key = "pipeline"
            row = pipeline(body, timing, counts, mode)
        elif "direct_exit" in symbol:
            key = "exit"
            row = exit_cost(body, timing)
        else:
            key = "middle" if "middle" in symbol else ("I" if "ILb1" in symbol else "F")
            row = standalone(body, timing, key, mode)
        # Each of the two carry multipliers must give identical prices.
        assert result.setdefault(key, row) == row
    return result


def interval(data, length):
    return total((length, data["middle"]), (length-1, data["pipeline"]),
                 (1, data["F"]), (1, data["I"]), (1, data["exit"]))


def audit(root):
    stage(root, False)
    profiles = {}
    for name, mode, _ in cases():
        result = inspect(root/name, mode)
        assert profiles.setdefault(mode, result) == result
    print("Warp visits, encoded spacing, nonempty waits, LDG visits, full-lane LDG bytes")
    for mode, data in profiles.items():
        print(mode, data)
        print("interior", total((1, data["pipeline"]), (1, data["middle"])))
        for length in (PLAIN, MIXED):
            base = interval(profiles["reference"], length)
            trial = interval(data, length)
            delta = tuple(round(100*(b-a)/a, 6) for a, b in zip(base, trial, strict=True))
            print(length, trial, "overhead %", delta)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable image and path checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    audit(cli.parse_args().root)
