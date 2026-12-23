"""Audit the linked T4 builds and count the resulting dependent warp paths."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from hashlib import sha256
from pathlib import Path
import re

from gfn_discovery_middle_reuse import CASES, IMAGES
from gfn_discovery_middle_reuse_sass import ROW
from gfn_discovery_middle_sectors import BANK, DEEP, TWINS
from gfn_discovery_parity_native import inspect
from gfn_discovery_parity_work import percent, slice_work, trial_costs
from gfn_discovery_torus_native import verify_digest
from gfn_family_gauge_sass import SYMBOL
from gfn_family_middle_pairs import ARMS, CONTROL, FOLLOWUP, MODES, VECTOR, stage
from gfn_skip_counts import MIDDLE, instructions, opcode
from gfn_skip_root_stalls import LOAD_BYTES, controls

EXPECTED = "3309037c8643a2dacc485015bdcfc6002c92a00a778b23f0548ca8b481223419"


def alignment():
    """Enumerate sector ownership of each half-warp pair, including reflection."""
    assert BANK % 32 == TWINS % 32 == 0
    for base in (512, 8192):
        step = 1 if base == 512 else 2
        prior = (base-2)//15
        for i in range(0, base, step):
            for direction in (0, 1):
                single = 8*(2+2*prior+direction*base+i)
                assert single//32 == (single+8*step-1)//32
            first = 8*17480+16*((0 if base == 512 else 512)+i)
            assert first//32 == (first+16*step-1)//32
            for plane in range(7):
                origin = TWINS+16*(7*prior+plane*base)
                for j in (i, base-i-step):
                    begin = origin+16*j
                    assert begin//32 == (begin+16*step-1)//32


def traffic(body, arm):
    roots = []
    data = 0
    for op in body:
        name = opcode(op)
        if not name.startswith("LDG."):
            continue
        assert not op.startswith("@")
        if name == "LDG.E.SYS":
            data += 1
        else:
            assert ".CONSTANT." in name
            roots.append((op, LOAD_BYTES[name]))
    assert data == 16
    # Distinguish deep planes by the displacement after the start bias.
    deep = {0x133380: 4, 0x1b3380: 4}
    if arm in VECTOR:
        deep = {0x1b3380: 8}
    if "limb" not in MODES[arm]:
        deep[0x133380 if arm in VECTOR else 0xb3380] = 4
    for offset, width in deep.items():
        matches = [size for op, size in roots if op.endswith(f"+{offset:#x}]")]
        assert matches == [width], (arm, hex(offset), matches)
    assert BANK-4*DEEP*2 == 0x1b3380
    widths = Counter(size for _, size in roots)
    # Each shallow site uses one sector. Each full-width lane-private
    # site spans 32 lanes times its width, in aligned 32-byte sectors.
    sectors = len(roots) - len(deep) + sum(32*width//32 for width in deep.values())
    return sectors, sum(widths.elements()), tuple(widths[k] for k in (4,8,16))


def check(folder, arm):
    """Include rejected builds with stack traffic in the comparison."""
    text = (folder/"assembly.txt").read_text()
    binary = (folder/"square.cubin").read_bytes()
    assert (folder/"check").read_bytes().count(binary) == 1
    entries = instructions(text, False, kernel_count=8)
    assert entries == instructions((folder/"second.txt").read_text(), True, kernel_count=8)
    timing = controls(folder, entries)
    hashes = {}
    for block in text.split("Function : ")[1:]:
        name = block.split()[0]
        words = ROW.findall(block)
        assert len(words) == len(entries[name])
        raw = b"".join(int(word, 16).to_bytes(8, "little")
                       for _, _, low, high in words for word in (low, high))
        assert binary.count(raw) == 1
        hashes["compare" if "compare" in name else name] = sha256(raw).hexdigest()
    middle_hash = hashes.pop(SYMBOL)
    assert len(hashes) == 7

    end = entries[SYMBOL].index("EXIT")+1
    body = entries[SYMBOL][:end]
    ops = Counter(map(opcode, body))
    assert not any(op.startswith(("BRA", "BRX", "CALL", "JMP", "RET", "BSSY", "BSYNC")) for op in ops)
    assert body.count("BAR.SYNC 0x0") == 2 and ops["STG.E.SYS"] == 16
    resources = (folder/"resource.txt").read_text()
    match = re.search(rf"Function {SYMBOL}:\s+REG:(\d+) STACK:(\d+) SHARED:(\d+) LOCAL:(\d+)", resources)
    registers, stack, shared, local = map(int, match.groups())
    assert 0 < registers <= 80 and shared == 17408 and local == 0
    log = (folder/"compiler.txt").read_text().split("Function properties for "+SYMBOL)[1]
    usage = re.match(r"\s*(\d+) bytes stack frame, (\d+) bytes spill stores, (\d+) bytes spill loads", log)
    frame, stores, loads = map(int, usage.groups())
    assert frame == stack and stores == loads
    assert bool(stack) == bool(stores)
    for prefix in ("LDL", "STL"):
        local_ops = [line for line in body if opcode(line).startswith(prefix)]
        assert all(line.startswith(prefix) for line in local_ops)
        assert all(opcode(line).removesuffix(".64") in (prefix, prefix+".LU")
                   for line in local_ops)
        assert sum(8 if opcode(line).endswith(".64") else 4 for line in local_ops) == stores
    if not stack:
        with redirect_stdout(None):
            inspect(folder, expected_digest=sha256(binary).hexdigest())
    times = timing[SYMBOL][:end]
    counts = (end, sum(delay for delay, _ in times), sum(mask != 0 for _, mask in times))
    return (counts, traffic(body, arm), registers, stack, stores, middle_hash), hashes


def compare(paths):
    alignment()
    records = {}
    qualified = []
    for collection, path in paths:
        with redirect_stdout(None):
            stage(path, False, collection)
    for case in CASES:
        base = paths[0][1]/f"{case}_{CONTROL}"/"parity"
        digest = verify_digest(base, IMAGES[case, CONTROL])
        with redirect_stdout(None):
            code, times = inspect(base, expected_digest=digest)
            table, _ = trial_costs(base, code, times)
        reference, exterior = check(base, CONTROL)
        assert reference[0] == table["middle"] == (1286,2746,55)
        assert reference[1][:2] == (42,440)
        for arms, path in paths:
            for arm in arms:
                row, outside = check(path/f"{case}_{arm}"/"parity", arm)
                assert outside == exterior, (case, arm)
                assert records.setdefault(arm, row) == row, (case, arm)
                (visits, spacing, waits), (sectors, size, widths), regs, stack, spill, digest = row
                deltas = []
                eligible = stack == 0 and sectors < reference[1][0]
                for length in (1537,1584):
                    for price in ("sum", "peak"):
                        old = slice_work(table, length, price)
                        new = slice_work(table, length, price, middle=row[0])
                        assert all(x-y == length*MIDDLE*(a-b)
                                   for x,y,a,b in zip(old,new,reference[0],row[0],strict=True))
                        eligible &= old[0] > new[0] and old[1] > new[1] and old[2] >= new[2]
                        deltas.append(percent(old,new))
                if eligible:
                    qualified.append((case, arm))
                if case == CASES[0]:
                    print(arm, visits, spacing, waits, sectors, size, widths, regs, stack, spill,
                          digest[:12], "1584 sum/peak", deltas[-2:])
    print("Native comparisons", len(CASES)*len(records), "passing", qualified)
    signature = sha256("".join(r[-1] for r in records.values()).encode()).hexdigest()
    assert signature == EXPECTED
    print("Ordered middle digest", signature)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required for native validation")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("initial", type=Path)
    parser.add_argument("followup", type=Path)
    parser.add_argument("vector", type=Path)
    args = parser.parse_args()
    compare(((ARMS,args.initial),(FOLLOWUP,args.followup),(VECTOR,args.vector)))
