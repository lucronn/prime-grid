"""Recount the linked d484 B/Q images, charging one successful grid poll.

The three schedule metrics are converged warp visits, encoded instruction
spacing and instructions with a nonzero dependency wait mask. Byte totals
for local memory assume 32 active lanes, including on masked instructions.
"""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from hashlib import sha256
from itertools import product
from pathlib import Path
import re
from struct import pack

from gfn_discovery_direct_paths import target, visit
from gfn_discovery_middle_reuse_sass import DEEP, ROW, SYMBOLS
from gfn_discovery_parity_work import EXIT_BLOCKS, paths as exterior
from gfn_discovery_rotated_sass import SHAPES
from gfn_family_column import MAPPED_TABLE, REMAPPED
from gfn_family_column_connected import EXPECTED
from gfn_family_column_forty import REFERENCE
from gfn_family_column_pairs_audit import paths
from gfn_family_ordinal_link import rows
from gfn_family_ordinal_native import resident as archived_resident
from gfn_family_ordinal_t4 import EXPECTED as ORDINAL, sections
from gfn_family_square_plain_cost import peaks
from gfn_family_wide_native import tally
from gfn_fourth_link_cost import BASE, LENGTH, dispatch
from gfn_skip_counts import MIDDLE, instructions, opcode
from gfn_skip_root_stalls import LOAD_BYTES


WIDTHS = (1, 2, 4, 8, 16)
DIRECT = "f482ed80f45dc28a4e4e2e6bb91df15533256f639ef1db8fd3bf810246c91342"


def symbols():
    names = {"BM": SYMBOLS["B"], "QM": "_ZN17quartet_transform6detail6middleEPjPKNS_4BankE"}
    for arm, transform, ring in (("B", "16folded_transform", "8resident"),
                                 ("Q", "17quartet_transform", "16quartet_resident")):
        for inverse, role in enumerate("FI"):
            names[arm+role] = f"_ZN{transform}6detail7columnsILb{inverse}EEEvPjPKjPKNS_4BankE"
        for factor in "13":
            names[arm+factor] = f"_ZN{ring}8pipelineILi{factor}EEEvPjPKN{transform}4BankEPKtPKhPh"
    for factor in "13":
        names["E"+factor] = f"_ZN11direct_exit5carryILi{factor}EEEvPKjPKtPjPKhPh"
    return names


def resources(name, symbol, compiler, report):
    """Keep frame and spill bytes visible even when a launch target is missed."""
    shape = "middle" if name.endswith("M") else next(key for key in SHAPES if key in symbol)
    threads, shared, dynamic, required = SHAPES[shape]
    record, = re.findall(rf"Function {symbol}:\s+REG:(\d+) STACK:(\d+) SHARED:(\d+) LOCAL:(\d+)", report)
    regs, stack, used, local = map(int, record)
    entry, = [s for s in compiler.split("Compiling entry function '") if s.startswith(symbol+"' for 'sm_75'")]
    frame, stores, loads = map(int, re.search(
        r"(\d+) bytes stack frame, (\d+) bytes spill stores, (\d+) bytes spill loads", entry).groups())
    assert stack == frame and regs == int(re.search(r"Used (\d+) registers", entry)[1])
    assert used == shared and (re.findall(r"(\d+) bytes smem", entry) or ["0"]) == [str(shared)]
    capacity = min(1024//threads, 65536//(threads*((regs+7)//8*8)), 65536//(shared+dynamic))
    print(name, "regs shared local frame spill-store spill-load", regs, used, local, frame, stores, loads,
          "block limit/required", capacity, required)
    assert capacity >= required and not (local or frame or stores or loads)
    assert regs <= (80 if name.endswith("M") else 64)


def native(folder, names=None):
    """Bind both disassemblers to named ELF sections, including identical kernels."""
    listing = (folder/"assembly.txt").read_text()
    blocks = listing.split("Function : ")[1:]
    code = instructions(listing, False, kernel_count=len(blocks))
    assert code == instructions((folder/"second.txt").read_text(), True, kernel_count=len(blocks))
    compiler = (folder/"compiler.txt").read_text()
    report = (folder/"resource.txt").read_text()
    assert "48640 bytes cmem[3]" in compiler and "CONSTANT[3]:48640" in report
    images = [path.read_bytes() for path in sorted(folder.glob("*.cubin"))]
    modules = [sections(image) for image in images]
    if names is None:
        names = symbols()
    assert set(names.values()) <= code.keys(), set(names.values()) - code.keys()
    owners, clocks, digests = {}, {}, {}
    for block in blocks:
        symbol = block.split()[0]
        records = ROW.findall(block)
        assert len(records) == len(code[symbol]) > 0
        words = [(int(lo, 16), int(hi, 16)) for _, _, lo, hi in records]
        raw = b"".join(pack("<QQ", lo, hi) for lo, hi in words)
        key = ".text."+symbol
        owner, = [i for i, module in enumerate(modules) if key in module]
        assert raw == modules[owner][key], symbol
        owners[symbol] = owner
        clocks[symbol] = [(hi >> 41 & 15, hi >> 52 & 63) for _, hi in words]
        digests[symbol] = sha256(raw).hexdigest()
    resident, = {owners[symbol] for symbol in names.values() if "pipeline" in symbol}
    main, = {owners[symbol] for symbol in names.values() if "pipeline" not in symbol}
    assert resident != main
    table = modules[resident][".nv.constant3"]
    assert len(table) == 48640
    assert [sha256(part).hexdigest() for part in (table[:24320], table[24320:])] == [DIRECT, REMAPPED]
    counts, active = dispatch(folder, images)
    blocks = rows((folder/MAPPED_TABLE).read_text())
    epochs = list(zip(*(row[:-1] for row in blocks), strict=True))
    assert len(epochs) == 142 and active == 78
    result = {}
    for name, symbol in names.items():
        resources(name, symbol, compiler, report)
        if name in ("B1", "B3"):
            assert digests[symbol] == EXPECTED["S"+name[-1]]
        elif name in ("BM", "BF", "BI", "E1", "E3"):
            # The archive gives exterior columns and exits a second template
            # parameter. Its false specialization is the original layout.
            old = symbol if name == "BM" else symbol.replace("EEE", "ELb0EEE")
            assert digests[symbol] == ORDINAL[old], (name, digests[symbol])
        else:
            print(name, "text SHA256", digests[symbol])
        result[name] = code[symbol], clocks[symbol]
    return result, counts, epochs


def weighted(*terms):
    return tuple(sum(n*row[i] for n, row in terms) for i in range(len(terms[0][1])))


def measure(code, clock, route):
    """Append a histogram of LDG widths and full-warp local load/store bytes."""
    widths, local = Counter(), Counter()
    for pc in route:
        op = opcode(code[pc])
        if op.startswith("LDG."):
            widths[LOAD_BYTES[op.replace(".U.", ".")]] += 1
        if op.startswith(("LDL", "STL")):
            match = re.fullmatch(r"(LDL|STL)(?:\.LU)?(?:\.(64|128|U8|S8|U16|S16))?", op)
            assert match, code[pc]
            local[match[1]] += 32*int((match[2] or "32").lstrip("US"))//8
    assert widths.keys() <= set(WIDTHS)
    return (*tally(route, clock), *(widths[w] for w in WIDTHS), local["LDL"], local["STL"])


def standalone(name, code, clock):
    route = range(code.index("EXIT")+1)
    result = measure(code, clock, route)
    with redirect_stdout(None):
        checked = exterior(code, clock)
    if name.startswith("E"):
        short = measure(code, clock, range(code.index("@P0 EXIT")+1))
        result = weighted((8*EXIT_BLOCKS-3, result), (3, short))
    else:
        # All three transforms fetch and store the 16 scalar data words.
        loads = [code[i] for i in route if opcode(code[i]).startswith("LDG.")]
        assert result[5] >= 16 and all(not line.startswith("@") for line in loads)
        assert sum(opcode(code[i]) == "STG.E.SYS" for i in route) == 16
        root_sites = len(loads)-16
        lane_bytes = sum(w*n for w, n in zip(WIDTHS, result[3:8], strict=True))-64
        print(name, "root LDGs/warp, bytes/lane", root_sites, lane_bytes)
        if name.endswith("M"):
            deep = [s[s.rindex("+"):] for s in loads if s.endswith(tuple(DEEP))]
            # The three lane-private planes each use four sectors. Other
            # aligned shallow loads each address one sector on this layout.
            if sorted(deep) == sorted(DEEP):
                print(name, "layout root sectors/warp", root_sites+9)
            else:
                print(name, "unrecognized deep offsets, root sectors unverified")
            if name == "BM":
                assert (root_sites, lane_bytes, sorted(deep)) == (33, 440, sorted(DEEP))
                assert result[:3] == (1286, 2746, 55)
    assert result[:3] == checked
    print(name, "grid" if name.startswith("E") else "per warp", result)
    return result


def pipeline(folder, name, code, clock, counts, epochs):
    """Weight converged paths and recover prologue boundaries from branch targets."""
    routes, start = paths(code)
    assert routes.keys() == counts.keys()
    end = routes["F"][-1]
    head = target(code[end+8])
    assert code[end+3] == "@P0 EXIT" and head < start
    a, b, c, d, e = [i for i in range(head) if opcode(code[i]) == "BRA"]
    join = target(code[a])
    assert [target(code[i]) for i in (b, c, d, e)] == [join, e+1, join, join]
    assert sum(code[i].startswith("LDC ") for i in range(a+1, b)) == 1
    assert e < join < head and code[join+1] == "BAR.SYNC 0x0"
    assert target(code[head+1]) == start
    # In the common grid path only warp zero also issues the leader code.
    # Locate its skip and successful poll by their shared reconvergence.
    forks = [i for i in range(head+2, start) if opcode(code[i]) == "BRA"]
    skip, done = [i for i in forks if sum(target(code[j]) == target(code[i]) for j in forks) == 2]
    common = visit(code, head+2, start, [skip])
    leader = visit(code, head+2, start, [done])
    assert set(leader)-set(common) == set(range(skip+1, done+1))

    def charge(route):
        return measure(code, clock, route)

    # Warp one covers both sides of the 35-lane test. Each of the 78
    # populated slots uses two warps for singles and eight for twins.
    bank = weighted((10, charge(range(b+1, c+1))), (9, charge(range(c+1, d+1))),
                    (8, charge(range(d+1, e+1))), (2, charge(range(e+1, join))))
    setup = weighted((1280, charge(range(a+1))), (1280, charge(range(join, head))),
                     (800, charge(range(a+1, b+1))), (78, bank))
    fixed = weighted((1, setup), (1280*142, charge([head, head+1, end+1, end+2, end+3])),
                     (1280*141, charge(range(end+4, end+9))), (40*141, charge(31*common+leader)))
    costs = {role: charge(route) for role, route in routes.items()}
    roles = weighted(*((n, costs[key]) for key, n in counts.items()))
    result = weighted((1, fixed), (1, roles))
    if name.startswith("B"):
        old, regular = archived_resident(folder, code, clock, False)
        assert result[:3] == old and costs["C"][:3] == regular and setup[0] == 40902
    peak = []
    for i in range(3):
        work, largest, _, _ = peaks(epochs, costs, costs, i)
        assert work == roles[i]
        peak.append(fixed[i]+2*bank[i]+40*largest)
    print(name, "roles F I C", costs["F"], costs["I"], costs["C"])
    print(name, "preload", setup, "resident", result, "epoch peak", tuple(peak))
    return result, tuple(peak)


def audit(folder):
    print(folder, "visits, spacing, waits, LDG counts by byte width", WIDTHS, "full-lane LDL/STL bytes")
    kernels, counts, epochs = native(folder)
    work, peak = {}, {}
    for name, (code, clock) in kernels.items():
        if name in ("B1", "B3", "Q1", "Q3"):
            work[name], peak[name] = pipeline(folder, name, code, clock, counts, epochs)
        else:
            work[name] = standalone(name, code, clock)
            peak[name] = work[name][:3]
    for name in ("M", "F", "I", "1", "3"):
        print(name, "Q minus B", weighted((1, work["Q"+name]), (-1, work["B"+name])))
    for name in ("M", "F"):
        def histogram(arm):
            code, _ = kernels[arm+name]
            return Counter(opcode(line) for line in code[:code.index("EXIT")+1])

        difference = histogram("Q")
        difference.subtract(histogram("B"))
        assert difference.total() == work["Q"+name][0]-work["B"+name][0]
        print(name, "opcode delta", sorted((op, n) for op, n in difference.items() if n))

    # Extremes of every possible mixture of interior factors and final carry.
    # An axis peak charges each epoch's busiest block to all forty blocks.
    bound = tuple(b+y-x for b, x, y in zip(BASE, *REFERENCE, strict=True))
    for mode, values, reference in (("sum", work, BASE), ("peak", peak, bound)):
        seen = set()
        for factor, last in product("13", repeat=2):
            def interval(arm):
                return weighted((LENGTH*MIDDLE, values[arm+"M"]), (MIDDLE, values[arm+"F"]),
                                (MIDDLE, values[arm+"I"]), (LENGTH-1, values[arm+factor]),
                                (1, values["E"+last]))

            control, trial = interval("B"), interval("Q")
            assert control[:3] == reference, (mode, control, reference)
            if (control, trial) in seen:
                continue
            seen.add((control, trial))
            delta = weighted((1, trial), (-1, control))
            print(mode, "interior/exit", factor, last, "B", control, "Q", trial, "Q minus B", delta)
            print(mode, "schedule reductions %", tuple(round(-100*d/r, 6)
                  for d, r in zip(delta[:3], reference, strict=True)))
        if len(seen) == 1:
            print(mode, "all four factor combinations agree")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable native verification assertions")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("folders", type=Path, nargs="+")
    for path in cli.parse_args().folders:
        audit(path)
