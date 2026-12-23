"""Compare the B and repaired gauge middle kernels in standalone sm_75 cubins."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path
import re

from gfn_discovery_middle_reuse import CASES
from gfn_discovery_middle_reuse_sass import ROW, _profile
from gfn_discovery_middle_sectors import BANK, DEEP, UNIT
from gfn_skip_counts import MIDDLE, instructions, opcode
from gfn_skip_root_stalls import LOAD_BYTES, controls, metrics


ARMS = ("shared_both", "gauge")
SYMBOL = "_ZN14pair_transform6detail6middleEPjPKNS_4BankE"
FIELDS = ("visits", "spacing", "waits", "loads", "root_loads", "root_sectors", "root_bytes")
ADDRESS = re.compile(r"\[(U?R\d+)(?:\+(-?0x[0-9a-f]+))?\]$")


def traffic(body, arm):
    """Count 32-byte root requests per warp before caches, and bytes per lane."""
    widths = Counter()
    deep = []
    data = 0
    slots = Counter()
    for line in body:
        op = opcode(line)
        if not op.startswith("LDG."):
            continue
        if line.startswith("@") or op not in LOAD_BYTES:
            raise ValueError("unsupported load " + line)
        if op == "LDG.E.SYS":
            data += 1
            continue
        address = ADDRESS.search(line)
        if ".CONSTANT." not in op or not address:
            raise ValueError("unexpected root load " + line)
        base = address[1]
        offset = int(address[2] or "0", 16)
        size = LOAD_BYTES[op]
        widths[size] += 1
        slots[base, offset, size] += 1
        if size == 4 and base.startswith("R"):
            deep.append((base, offset))

    # The row carries a +512 bias, so start = DEEP + 256*row_index + lane.
    # The LDG displacement is one plane below its physical offset in Bank.
    planes = 3 if arm == "shared_both" else 2
    stride = 4*DEEP
    tail = BANK - planes*stride
    expected = [tail + (i-1)*stride for i in range(planes)]
    offsets = sorted(offset for _, offset in deep)
    if offsets != expected or len({base for base, _ in deep}) != 1:
        raise ValueError(f"{arm} deep loads {deep}, expected offsets {list(map(hex, expected))}")
    headers = [base for base, offset, size in slots if size == 4 and offset == 0]
    if data != 16 or len(headers) != 1 or slots[headers[0], 0, 4] != 1:
        raise ValueError(f"{arm} expected sixteen work loads and one field header")
    # The compiler split the uniform unit root into two scalar sites in
    # the gauge program. Each site is a separate request before caching.
    unit = [(offset, size) for base, offset, size in slots.elements()
            if base == headers[0] and UNIT <= offset < UNIT+8]
    expected_unit = [(UNIT, 8)] if arm == "shared_both" else [(UNIT, 4), (UNIT+4, 4)]
    if sorted(unit) != expected_unit:
        raise ValueError(f"{arm} unexpected unit-root loads {unit}")

    # A uniform lookup and the adjacent d13 half-warp lookups each need
    # one sector. Each full-warp d17 plane occupies four aligned sectors.
    loads = widths.total()
    sectors = loads + 3*len(deep)
    lane_bytes = sum(size*count for size, count in widths.items())
    return dict(root_loads=loads, root_sectors=sectors, root_bytes=lane_bytes,
                widths=dict(sorted(widths.items())), deep_offsets=tuple(map(hex, offsets)),
                repeated=[site for site, count in slots.items() if count > 1])


def summarize(folder: Path, arm: str) -> dict:
    """Profile one parity build. Include control fields in the machine code hashes."""
    if arm not in ARMS:
        raise ValueError(arm)
    listing = (folder/"assembly.txt").read_text()
    code = instructions(listing, False, kernel_count=8)
    timing = controls(folder, code)
    hashes = {}
    for block in listing.split("Function : ")[1:]:
        name = block.split()[0]
        key = "compare" if "compare" in name else name
        words = ROW.findall(block)
        if key in hashes or len(words) != len(code[name]):
            raise ValueError("duplicate or incomplete kernel " + name)
        raw = b"".join(int(word, 16).to_bytes(8, "little")
                       for _, _, lo, hi in words for word in (lo, hi))
        hashes[key] = sha256(raw).hexdigest()

    lines = code[SYMBOL]
    end = lines.index("EXIT")+1
    body = lines[:end]
    if lines[end:] != ["BRA "+hex(16*end)] + ["NOP"]*(len(lines)-end-1):
        raise ValueError("unexpected middle exit padding")
    for line in body:
        if opcode(line).startswith(("BRA", "BRX", "CALL", "RET", "JMP", "LDL", "STL",
                                    "BSSY", "BSYNC")):
            raise ValueError("unsupported middle path " + line)
    ops = Counter(map(opcode, body))
    if ops["EXIT"] != 1 or body.count("BAR.SYNC 0x0") != 2 or ops["STG.E.SYS"] != 16:
        raise ValueError("unexpected middle control flow or stores")
    resources = (folder/"resource.txt").read_text()
    entry = re.search(rf"Function {SYMBOL}:\s+REG:(\d+) STACK:0 SHARED:17408 LOCAL:0", resources)
    if not entry or not 0 < int(entry[1]) <= 80:
        raise ValueError("invalid middle resource usage")

    visits, spacing, waits, loads, size = metrics(body, timing[SYMBOL], range(end))
    row = dict(visits=visits, spacing=spacing, waits=waits, loads=loads,
               registers=int(entry[1]), hash=hashes.pop(SYMBOL), exterior=hashes,
               **traffic(body, arm))
    if size != row["root_bytes"] + 16*4 or loads != row["root_loads"] + 16:
        raise ValueError("inconsistent middle load accounting")
    if arm == "shared_both":
        reference = _profile(listing.split("Function : " + SYMBOL)[1].split("Function : ")[0])
        if any(row[key] != value for key, value in reference.items()):
            raise ValueError("B disagrees with the archived middle profiler")
    return row


def compare(root: Path) -> dict:
    """Compare both plans and expose any changes outside the middle."""
    rows = {}
    for case in CASES:
        for arm in ARMS:
            row = summarize(root/f"{case}_{arm}"/"parity", arm)
            rows[case, arm] = row
            print(case, arm, {key: value for key, value in row.items() if key != "exterior"})
        base, trial = (rows[case, arm] for arm in ARMS)
        if base["exterior"] != trial["exterior"]:
            changed = [name for name, digest in base["exterior"].items()
                       if trial["exterior"].get(name) != digest]
            raise ValueError(f"{case} changed exterior kernels {changed}")
        delta = {key: trial[key] - base[key] for key in FIELDS}
        print(case, "seven exterior kernels matched, gauge minus B", delta)
        if base["widths"] != {4: 4, 8: 5, 16: 24} or base["root_sectors"] != 42:
            raise ValueError(f"{case} B traffic differs from the reference")
        if trial["widths"] != {4: 5, 8: 2, 16: 28} or trial["root_sectors"] != 41:
            raise ValueError(f"{case} gauge load widths or sector count changed")
        saved = -delta["root_sectors"]
        if saved > 0:
            print(case, "requested MiB saved per square", saved*32*MIDDLE/(1 << 20),
                  "extra visits, spacing and waits per sector saved",
                  tuple(delta[key]/saved for key in ("visits", "spacing", "waits")))
    for arm in ARMS:
        if len({rows[case, arm]["hash"] for case in CASES}) != 1:
            raise ValueError(f"{arm} middle machine code differs between plans")
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the machine code checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    compare(parser.parse_args().root)
