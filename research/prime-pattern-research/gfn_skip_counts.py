"""Reconcile offline NVIDIA assembly and count arithmetic work for the signed parity ring."""

from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
import re

from gfn_direct_sass import path
from gfn_skip_ring import ARMS, compare_sources, digest


PIN = "922ae61c74a269be534a2a9e1fa0de0f8277723c63ba8049d8aa5028990cfc4c"
COLUMNS = 22*16
CARRIES = 32*16
TILES = 128
MIDDLE = 11*(1 << 21)//(16*32)


def instructions(text, second, *, kernel_count=5):
    """Normalize symbolic targets, including the convergence and barrier subroutines."""
    assert re.search(r"\.target\s+sm_75\b", text)
    delimiter = r"\.section\s+\.text\." if second else r"Function : "
    result = {}
    for block in re.split(delimiter, text)[1:]:
        name = re.match(r"\w+", block)[0]
        labels = {}
        lines = []
        for row in block.splitlines():
            line = row.strip()
            if second and line.endswith(":"):
                labels[line[:-1]] = hex(16*len(lines))
            match = re.match(r"/\*([a-f0-9]+)\*/\s+([^;]+);", line)
            if match:
                assert int(match[1],16) == 16*len(lines)
                lines.append(" ".join(match[2].replace(".reuse", "").split()))
        if second:
            lines = [re.sub(r"\x60\(([^)]+)\)", lambda m: labels[m[1]], line) for line in lines]
        assert name not in result
        result[name] = lines
    assert len(result)==kernel_count
    return result


def verified(folder):
    a = instructions((folder/"assembly.txt").read_text(), False)
    b = instructions((folder/"second.txt").read_text(), True)
    assert a.keys()==b.keys()
    log = (folder/"compiler.txt").read_text()
    resources = (folder/"resource.txt").read_text()
    registers = []
    for name, lines in a.items():
        for i, (left, right) in enumerate(zip(lines, b[name], strict=True)):
            assert left == right, (name, i, left, right)
        entry, = [s for s in log.split("Compiling entry function '") if s.startswith(name+"' for 'sm_75'")]
        assert "0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads" in entry
        count, shared = map(int, re.search(r"Used (\d+) registers, .*?(\d+) bytes smem", entry).groups())
        row = re.search(rf"Function {name}:\s+REG:(\d+) STACK:(\d+) SHARED:(\d+) LOCAL:(\d+)", resources)
        assert tuple(map(int, row.groups())) == (count, 0, shared, 0)
        middle = "6middle" in name
        assert shared == (17408 if middle else 32768)
        assert count <= (80 if middle else 64)
        registers.append(count)
    print(folder.name, "matched instructions, registers", sum(map(len,a.values())), registers)
    return a


def opcode(line):
    return line.split()[int(line.startswith("@"))]


def ring_counts(lines, parity):
    """Derive active arm endpoints from the compiled role and epoch tests."""
    def target(i):
        assert opcode(lines[i]) == "BRA"
        address = int(lines[i].split()[-1],16)
        assert address%16 == 0
        return address//16

    entry = 87 if parity else 86
    dispatch = target(entry)
    end = target(entry+3)
    carry = target(entry+5)
    branches = [i for i in range(dispatch, dispatch+32) if opcode(lines[i])=="BRA"]
    inverse, held, exit_branch = map(target, branches)
    forward = branches[-1]+1
    assert exit_branch == end and lines[end+2].endswith(" EXIT")
    assert 0 < carry < dispatch < forward < held < inverse < end
    assert all(lines[stop-1]=="BRA "+hex(end*16) for stop in (dispatch, held, inverse))
    sections = [(carry, dispatch, CARRIES*TILES), (forward, held, COLUMNS*TILES),
                (held, inverse, COLUMNS), (inverse, end, COLUMNS*(TILES-1))]
    totals = Counter()
    lengths = []
    for start, stop, warps in sections:
        counts = Counter(opcode(line) for line in lines[start:stop])
        for line in lines[start:stop]:
            op = opcode(line)
            if op.startswith(("CALL","BRA","JMP","RET","BRX","EXIT")):
                assert op=="BRA.DIV" or line=="BRA "+hex(end*16)
        is_carry = start == carry
        assert counts["BAR.SYNC"]==(2 if is_carry else 1)
        assert counts["SHFL.BFLY"]==8*counts["BRA.DIV"]==(0 if is_carry else 8)
        assert counts["STG.E.SYS"]==(11 if is_carry else 16)
        assert counts["SHFL.UP"]==counts["STG.E.U8.SYS"]==int(is_carry and parity)
        assert counts["LDG.E.U8.SYS"]==2*int(is_carry and parity)
        lengths.append(counts.total())
        totals.update({op:n*warps for op,n in counts.items()})
    # The inverse and held branches leave early. Forward and four idle slots
    # traverse all the dispatch instructions.
    forward_fee, held_fee, inverse_fee = [i-dispatch+1 for i in reversed(branches)]
    dispatch_fee = COLUMNS*((TILES+4)*forward_fee+held_fee+(TILES-1)*inverse_fee)
    return totals, lengths, dispatch_fee


def audit(root):
    compare_sources(root)
    assert digest(root)==PIN
    base = {}
    for arm in ARMS:
        kernels = verified(root/arm)
        middle, = [v for name,v in kernels.items() if "6middle" in name]
        core, loops, conditional = path(middle[:middle.index("EXIT")+1])
        assert not loops and not conditional and core["BAR.SYNC"]==2
        parity = arm.startswith("skipped")
        for mult in (1, 3):
            body, = [v for k,v in kernels.items() if f"8pipelineILi{mult}E" in k]
            ops, lengths, dispatch = ring_counts(body, parity)
            ops.update({op:n*MIDDLE for op,n in core.items()})
            direct = ops.total()
            full = direct+dispatch
            products = [ops[op]+ops[op+".U32"] for op in ("IMAD", "IMAD.HI", "IMAD.WIDE")]
            traffic = [sum(n for op,n in ops.items() if op.startswith(prefix)) for prefix in ("LDG.", "STG.")]
            print("Multiplier", mult, "sites", *lengths, core.total(), "visits", direct, full,
                  "products", *products, ops["IMAD.X"], "reads writes", *traffic)
            key = (arm.split("_")[1], mult)
            if not parity:
                assert direct == 184146432 and full == 185844128
                base[key] = direct, full
            else:
                old, old_full = base[key]
                assert direct < old and full < old_full
                print("Saved %, core and with dispatch", 100*(1-direct/old), 100*(1-full/old_full))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all native inspection checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    audit(cli.parse_args().folder)
