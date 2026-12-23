"""Reconstruct the single-poll warp paths of the three matched SM75 residents."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path
import re
from struct import pack

from gfn_discovery_byte_fan_audit import MMA, check_fan
from gfn_discovery_direct_paths import target, visit
from gfn_discovery_middle_reuse_sass import ROW
from gfn_discovery_parity_work import role_counts
from gfn_family_column_middle import sources
from gfn_skip_counts import instructions, opcode


EPOCHS = 142
WARPS = 40 * 32
CALLS = 1583
# The current schedule uses the B middle, not the older K control.
FIXED = 1584 * 1286 * 45056 + (641 + 592) * 45056 + 410 * (8257 * 8 - 3) + 230 * 3


def schedule():
    data = sources()
    image = bytearray()
    for name, length in (("gfn_aligned_octet_dispatch.inc", 142), ("gfn_family_column.inc", 143)):
        rows = re.findall(r"\{([\d, ]+)\}", data[name])
        blocks = [list(map(int, row.split(","))) for row in rows]
        assert len(blocks) == 40 and all(len(b) == length for b in blocks)
        for block in blocks:
            image.extend(pack("<152I", *block, *([0] * (152-length))))
    assert len(image) == 48640
    assert sum((b[-1] >> shift) & 15 == 15 for b in blocks for shift in (0, 4)) == 2
    weights = role_counts([b[:EPOCHS] for b in blocks])
    assert weights.pop("entry") == WARPS
    weights["seed"] = weights.pop("B") // 16
    weights["skip"] = 15 * weights["seed"]
    assert weights["seed"] == 32 and weights.total() == EPOCHS * WARPS
    return image, weights


def assembled(folder, schedule_bytes, controls):
    binary = (folder/"fan.cubin").read_bytes()
    listing = (folder/"cuobjdump.txt").read_text()
    second = (folder/"nvdisasm.txt").read_text()
    compiler = (folder/"compile.log").read_text()
    assert binary.count(schedule_bytes) == 1 and "48640 bytes cmem[3]" in compiler
    code = instructions(listing, False, kernel_count=4)
    assert code == instructions(second, True, kernel_count=4)
    sections = re.findall(r'\.section\s+\.text\.(\w+),[^\n]+\s+\.sectioninfo\s+@"SHI_REGISTERS=(\d+)"',
                          second)
    registers = {name: int(count) for name, count in sections}
    assert registers.keys() == code.keys()
    print(folder.name, "cubin", sha256(binary).hexdigest())
    for block in listing.split("Function : ")[1:]:
        name = block.split()[0]
        rows = ROW.findall(block)
        assert len(rows) == len(code[name])
        blob = b"".join(pack("<QQ", int(lo, 16), int(hi, 16)) for _, _, lo, hi in rows)
        assert blob in binary
        if name.startswith("_ZN11folded_ring"):
            assert controls.setdefault(name, blob) == blob
            continue
        mult = int(re.match(r"_ZN8resident8pipelineILi([13])E", name)[1])
        regs = registers[name]
        log = compiler.split("Function properties for "+name+"\n")[1].split("Compiling entry")[0]
        assert "0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads" in log
        assert f"Used {regs} registers, used 3 barriers" in log and regs <= 64
        words = [int(hi, 16) for _, _, _, hi in rows]
        yield mult, regs, code[name], words


def routes(code, start):
    d = start + 8
    assert opcode(code[d-1]) == "LDC" and "0x1ff" in code[d-2]
    carry = target(code[d])
    end = target(code[d+12])
    assert code[end] == "BSYNC B0"
    jumps = {"F": [], "I": [d+10], "idleI": [d+12],
             "C": [d, carry+7], "idleC": [d, carry+1], "seed": [d], "skip": [d, carry+12]}
    return {k: visit(code, start, end+1, branches) for k, branches in jumps.items()}


def column(code, path, arm, regs):
    seq = [code[i] for i in path]
    counts = Counter(map(opcode, seq))
    assert counts["LDG.E.SYS"] == counts["STG.E.SYS"] == 16
    assert counts["BAR.SYNC"] == seq.count("BAR.SYNC 0x1, 0x200") == 1
    assert counts["SHFL.BFLY"] == (8 if arm == "S" else 0)
    assert counts[MMA] == {"S": 0, "M": 48, "F": 32}[arm]
    assert all(not line.startswith("@") for line in seq if opcode(line) == MMA)
    if arm == "M":
        # Exclude only control ops without register writes from the dataflow check.
        body = [s for s in seq if not opcode(s).startswith(
            ("BRA", "BMOV", "BSSY", "BSYNC", "WARPSYNC", "PLOP3"))]
        return check_fan(body, regs)
    if arm == "F":
        assert all(line.endswith(", RZ") for line in seq if opcode(line) == MMA)
    return 0


def workload(arm, regs, code, words, weights):
    loop = 56 if arm == "S" else 38
    paths = routes(code, loop+40)
    assert paths.keys() == weights.keys()
    end = paths["F"][-1]
    ops = list(map(opcode, code))
    assert not any(s.startswith(("LDL", "STL")) for s in ops)

    def tally(path):
        return (len(path), sum(ops[i] == MMA for i in path),
                sum(ops[i].startswith("IMAD.HI") for i in path),
                sum(words[i] >> 41 & 15 for i in path), sum(bool(words[i] >> 52 & 63) for i in path))

    visits = [0] * len(code)

    def add(path, count):
        for i in path:
            visits[i] += count

    loads = [i for i in range(loop) if ops[i].startswith("LDG")]
    if arm == "S":
        assert loads == [25, 36, 37]
        assert [ops[i] for i in loads] == ["LDG.E.128.SYS", "LDG.E.64.SYS", "LDG.E.64.SYS"]
        assert [target(code[i]) for i in (5, 15, 22, 29, 32)] == [40, 40, 30, 40, 40]
        add(range(6), WARPS)
        add(range(6,16), 80*10)
        add(range(16,23), 78*10)
        # One divergent warp per active slot, 35 single and 238 twin entries.
        add(range(23,30), 78*2)
        add(range(30,33), 78*9)
        add(range(33,40), 78*8)
        add(range(40,loop), WARPS)
    else:
        assert loads == [16] and ops[16] == "LDG.E.128.SYS" and "0x22280" in code[16]
        assert not any(op.startswith("BRA") for op in ops[:loop])
        add(range(loop), WARPS)
    setup = sum(visits)
    assert [target(code[loop+i]) for i in (1,5,31,36)] == [loop+40, loop+38, loop+38, loop+25]
    assert [ops[loop+i] for i in (4,19,27,39)] == [
        "BAR.SYNC", "ATOM.E.ADD.STRONG.GPU", "LD.E.STRONG.GPU", "BAR.SYNC"]
    assert ops[end+3] == "EXIT" and ops[end+8] == "BRA.U" and target(code[end+8]) == loop
    add(range(loop,loop+2), EPOCHS*WARPS)
    add(range(loop+2,loop+6), (EPOCHS-1)*WARPS)
    add(range(loop+6,loop+32), (EPOCHS-1)*40)
    add(range(loop+38,loop+40), (EPOCHS-1)*WARPS)
    add(range(end+1,end+4), EPOCHS*WARPS)
    add(range(end+4,end+9), (EPOCHS-1)*WARPS)
    for key, path in paths.items():
        add(path, weights[key])
    # The compiler emits calls on the divergent fallbacks outside the chosen paths.
    assert all(not n or not ops[i].startswith(("CALL", "RET", "BPT")) for i, n in enumerate(visits))
    tied = [column(code, paths[key], arm, regs) for key in ("F", "I")]
    prices = {key: tally(path) for key, path in paths.items()}
    metrics = [tally([i]) for i in range(len(code))]
    total = tuple(sum(visits[i]*value for i, value in enumerate(values)) for values in zip(*metrics))
    assert total[0] == (sum(weights[k]*len(v) for k, v in paths.items()) + setup
                        + WARPS*(EPOCHS*5 + (EPOCHS-1)*11) + (EPOCHS-1)*40*26)
    print("Registers, setup, tied", regs, setup, tied, prices)
    print("Internal", total, "combined unit visits", CALLS*total[0]+FIXED)
    return total


def audit(root):
    data, weights = schedule()
    print("Schedule", sha256(data).hexdigest(), weights)
    print("Metrics: visits, IMMA, IMAD.HI, spacing, wait sites")
    controls, costs = {}, {}
    for arm in "SMF":
        for mult, regs, code, words in assembled(root/arm, data, controls):
            print(arm, mult)
            costs[arm, mult] = workload(arm, regs, code, words, weights)
    assert len(costs) == 6 and len(controls) == 2
    for mult in (1, 3):
        control = costs["S", mult]
        for arm in "MF":
            result = costs[arm, mult]
            unit, mma, high, spacing, waits = [CALLS*(x-y) for x, y in zip(control, result)]
            assert mma < 0
            print(arm, mult, "unit saved, %, 2xIMMA, 2xboth, IMMA break-even with high at 1 and 2",
                  unit, 100*unit/(CALLS*control[0]+FIXED), unit+mma, unit+mma+high,
                  1-unit/mma, 1-(unit+high)/mma, "spacing and waits saved", spacing, waits)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable verification")
    parser = ArgumentParser()
    parser.add_argument("root", type=Path)
    audit(parser.parse_args().root)
