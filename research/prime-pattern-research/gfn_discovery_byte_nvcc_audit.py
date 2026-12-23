"""Check the linked CUDA 13 T4 images and price one successful poll per barrier."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import re
from struct import pack
from unittest.mock import patch

from gfn_discovery_byte_barriers import critical, compare
from gfn_discovery_byte_fan_audit import MMA, words
from gfn_discovery_byte_nvcc import stage
from gfn_discovery_byte_resident_audit import CALLS, EPOCHS, FIXED, WARPS, column, schedule
from gfn_discovery_direct_paths import target, visit
import gfn_discovery_middle_reuse_sass as middle
from gfn_family_column_audit import _sections
from gfn_family_column_base_audit import port_addresses, workload
from gfn_family_column_connected import EXPECTED
from gfn_family_column_middle_t4 import IMAGE
from gfn_family_column_pairs_audit import paths
import gfn_family_column_t4 as pilot
from gfn_family_ordinal_link import rows
from gfn_family_wide_native import column_paths
from gfn_skip_counts import instructions, opcode


def identify(name, arm):
    stem, suffix = name.split("8pipelineILi")
    assert suffix[0] in "13" and suffix[1:] == "EEEvPjPKN16folded_transform4BankEPKtPKhPh"
    prefix = {"_ZN11folded_ring": "K", "_ZN10resident_m": "M", "_ZN10resident_f": "F",
              "_ZN8resident": "S" if arm == "combined" else arm}
    return prefix[stem] + suffix[0]


def linked(folder, dispatch, signatures, fixed):
    arm = folder.name
    stage(folder, arm, write=False)
    files = sorted(folder.glob("*.cubin"))
    assert len(files) == 3
    images = [file.read_bytes() for file in files]
    image, = [b for b in images if b".text._ZN8resident8pipeline" in b]
    main, = [b for b in images if b".text._ZN15reuse_transform" in b]
    if arm == "S":
        # The CUDA compiler embeds the build directory's CRC in the local name.
        assert re.fullmatch(b"[0-9a-f]{8}", image[3169:3177])
        assert sha256(image[:3169]+b"00000000"+image[3177:]).hexdigest() == IMAGE

    listing = (folder / "assembly.txt").read_text()
    secondary = (folder / "second.txt").read_text()
    count = 34 if arm == "combined" else 29
    code = instructions(listing, False, kernel_count=count)
    assert code == instructions(secondary, True, kernel_count=count)
    summary = middle.summarize(listing)
    assert not middle.verify(summary) and summary["B"]["visits"] == 1286
    pipeline = listing.split("Fatbin elf code:")[-1]
    with patch.object(pilot, "identify", lambda name: identify(name, arm)):
        profiles = pilot.native(pipeline)
        keys = {x + m for x in ("KSMF" if arm == "combined" else "K" + arm) for m in "13"}
        constants = _sections(image, keys, profiles, dispatch=dispatch)

    compiler = (folder / "compiler.txt").read_text()
    resources = (folder / "resource.txt").read_text()
    assert "48640 bytes cmem[3]" in compiler
    regs = dict(re.findall(r'\.section\s+\.text\.(\w+),[^\n]+\s+\.sectioninfo\s+@"SHI_REGISTERS=(\d+)"',
                           secondary))
    assert regs.keys() == code.keys()
    seen = set()
    for block in listing.split("Function : ")[1:]:
        symbol = block.split()[0]
        rows = middle.ROW.findall(block)
        assert len(rows) == len(code[symbol])
        blob = b"".join(pack("<QQ", int(lo, 16), int(hi, 16)) for _, _, lo, hi in rows)
        digest = sha256(blob).hexdigest()
        resident = "8pipelineILi" in symbol and "parity_ring" not in symbol
        assert blob in (image if resident else main)
        entry, = [s for s in compiler.split("Compiling entry function '")
                  if s.startswith(symbol + "' for 'sm_75'")]
        n = int(regs[symbol])
        assert f"Used {n} registers," in entry
        assert re.search(rf"Function {symbol}:\s+REG:{n} ", resources)
        if not resident:
            # The private snapshot comparison is the one extra entry in the joint trial.
            if "_GLOBAL__N" not in symbol:
                assert fixed.setdefault(symbol, digest) == digest
                seen.add(symbol)
            continue

        key = identify(symbol, arm)
        assert profiles[key]["digest"] == digest
        if key in EXPECTED:
            assert digest == EXPECTED[key]
        assert signatures.setdefault(key, digest) == digest
        assert constants[key] == ("38610000000000000000008000000000" if key[0] == "S"
                                  else "0000008000000000")
        assert n == (60 if key[0] == "S" else 64)
        assert "0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads" in entry
        assert f"Used {n} registers, used 3 barriers" in entry
        assert re.search(rf"Function {symbol}:\s+REG:{n} STACK:0 SHARED:0 LOCAL:0\b", resources)
        if key[0] == arm:
            yield int(key[1]), n, code[symbol], [int(hi, 16) for _, _, _, hi in rows]
    assert seen == fixed.keys() and len(seen) == 24
    print(arm, "matched entries", count, "column image", sha256(image).hexdigest())


def tensor_paths(code):
    inverse, forward = column_paths(code)
    start, end = inverse[0], inverse[-1]
    assert start == 94 and code[98].endswith("+0x5f00]")
    assert [target(code[i]) for i in (99, 101, 106, 110, 753)] == [745, end, 349, 340, end]
    assert "0x18," in code[102] and "0x1f," in code[107]
    branches = {"idleI": [99, 753], "idleC": [101], "C": [106], "seed": [], "skip": [110]}
    routes = {k: visit(code, start, end+1, jumps) for k, jumps in branches.items()}
    return dict(routes, I=inverse, F=forward)


def tensor_ports(code, path, inverse):
    """Require both 64-bit base pointers to stay live across all sixteen offsets."""
    lines = [code[i] for i in path]
    for op in ("LDG.E.SYS", "STG.E.SYS"):
        access = [i for i, s in enumerate(lines) if s.startswith(op)]
        assert len(access) == 16
        addresses = [re.search(r"\[R(\d+)(?:\+(0x\w+))?\]", lines[i]) for i in access]
        base, = {int(m[1]) for m in addresses}
        displacement = sorted(int(m[2] or "0", 16) for m in addresses)
        if (op == "STG.E.SYS") == inverse:
            stride = 256 if inverse else 64
            assert displacement == [128*(stride*side + 16*v + bit)
                                    for side in range(2) for v in range(4) for bit in range(2)]
        else:
            assert displacement == [4096*i for i in range(16)]
        for line in lines[access[0]:access[-1]]:
            match = re.match(r"(?:@\S+ )?(\S+) (?:P\d+, )?R(\d+),", line)
            if match and not match[1].startswith(("STG", "STS")):
                first = int(match[2])
                assert first + words(match[1]) <= base or first >= base+2, line


def setup_visits(code, arm):
    """The scalar has a split second warp. The byte preload uses predication."""
    visits = Counter()
    if arm == "S":
        assert [target(code[i]) for i in (6, 17, 21, 24, 32)] == [42, 42, 33, 42, 42]
        assert [opcode(code[i]) for i in (30, 39, 40)] == ["LDG.E.128.SYS"] + ["LDG.E.64.SYS"]*2
        assert "0x444a0" in code[30] and "0x2, RZ" in code[35] and "0x8," in code[38]
        spans = [(0, 7, WARPS), (7, 18, 80*10), (18, 22, 78*10), (22, 25, 78*9),
                 (25, 33, 78*8), (33, 42, 78*2), (42, 51, WARPS)]
        sectors = 78 * (119 + 2*18)
    else:
        assert code[16].startswith("@!P0 LDG.E.128.SYS") and code[28].startswith("@!P0 STS.128")
        assert "0x18d," in code[11] and "0x4450," in code[13] and "0x8," in code[15]
        assert all(not opcode(s).startswith("BRA") for s in code[:30])
        spans = [(0, 30, WARPS)]
        sectors = 78 * 199
    for first, end, count in spans:
        for i in range(first, end):
            visits[i] += count
    assert visits.total() == (40_902 if arm == "S" else 38_400)
    return visits, sectors


def price(folder, code, regs, high, weights):
    arm = folder.name
    ops = [opcode(s) for s in code]
    assert not any(op.startswith(("LDL", "STL")) for op in ops)
    routes = paths(code)[0] if arm == "S" else tensor_paths(code)
    assert routes.keys() == weights.keys()
    for k in "IF":
        tied = column(code, routes[k], arm, regs)
        if arm == "S":
            port_addresses(code, routes[k], "S", k == "I")
        else:
            tensor_ports(code, routes[k], k == "I")
        if arm == "M":
            print(k, "reused accumulator register pairs", tied)

    visits, sectors = setup_visits(code, arm)
    loop = max(visits)+1
    end = routes["F"][-1]
    assert target(code[end+8]) == loop and opcode(code[end+3]) == "EXIT"
    assert [target(code[loop+i])-loop for i in (1, 10, 17, 51, 56, 59)] == [64, 14, 58, 58, 45, 63]
    assert [ops[loop+i] for i in (14, 39, 47, 63)] == [
        "BAR.SYNC", "ATOM.E.ADD.STRONG.GPU", "LD.E.STRONG.GPU", "BAR.SYNC"]
    assert all(path[0] == loop+64 and path[-1] == end for path in routes.values())
    grid = visit(code, loop+2, loop+64, [loop+17])
    leader = visit(code, loop+2, loop+64, [loop+51])
    assert len(grid) == 16 and len(leader) == 50
    for path, count in [(range(loop, loop+2), EPOCHS*WARPS), (grid, (EPOCHS-1)*40*31),
                        (leader, (EPOCHS-1)*40), (range(end+1, end+4), EPOCHS*WARPS),
                        (range(end+4, end+9), (EPOCHS-1)*WARPS)]:
        for i in path:
            visits[i] += count
    for name, path in routes.items():
        for i in path:
            visits[i] += weights[name]
    assert not any(ops[i].startswith(("CALL", "RET", "BPT")) for i in visits)

    def metrics(counts):
        return (sum(counts.values()), sum(n for i, n in counts.items() if ops[i] == MMA),
                sum(n for i, n in counts.items() if ops[i].startswith("IMAD.HI")),
                sum(n*(high[i] >> 41 & 15) for i, n in counts.items()),
                sum(n for i, n in counts.items() if high[i] >> 52 & 63))

    roles = {k: metrics(Counter(path)) for k, path in routes.items()}
    total = metrics(visits)
    interval = CALLS * total[0] + FIXED
    if arm == "S":
        controls = [(word >> 41 & 15, word >> 52 & 63) for word in high]
        old = workload(folder, code, controls, routes)
        assert interval == old - 1584*(1327-1286)*45056 == 230_414_886_974
    print(arm, roles, "preload sectors", sectors, "resident", total, "mixed", interval)
    return total, critical(folder, roles, total), roles


def mix_bound(folder, costs, weights):
    """Bound a free choice of M or F for each direction at fixed code costs."""
    full_m, _, six = costs["M", 1]
    full_f, _, four = costs["F", 1]
    assert all(costs[arm, 1] == costs[arm, 3] for arm in "SMF")
    assert all(six[k] == four[k] for k in six if k not in ("F", "I"))
    assert weights["I"] == weights["F"] == 45056
    delta = {k: tuple(a-b for a, b in zip(four[k], six[k])) for k in ("F", "I")}
    assert delta == {"F": (14, -16, 0, -113, -5), "I": (6, -16, 0, -108, -8)}
    assert all(f-m == 45056*(x+y) for m, f, x, y in
               zip(full_m, full_f, delta["F"], delta["I"], strict=True))

    # Whenever both directions appear, an inverse job has at least the
    # largest carry assigned to any forward job in that epoch.
    blocks = rows((folder/"gfn_family_column.inc").read_text())
    leaders = Counter()
    for epoch in list(zip(*blocks, strict=True))[:EPOCHS]:
        actions = {(v & 3, v >> 24) for v in epoch}
        columns = {k for k, _ in actions if k}
        if len(columns) == 2:
            assert all(tile != 0 for _, tile in actions)
            if any(k == 1 and tile != 255 for k, tile in actions):
                assert any(k == 2 and tile != 255 for k, tile in actions)
        leaders[max(columns)] += 1
    assert leaders == {1: 2, 2: 140}

    # At a unit visit price the surcharges are IMMA, IMAD.HI, spacing, wait.
    # On the only region admitting an improvement, M wins forward and F
    # wins inverse. The two bounds use the exact dual weights in the note.
    for forward, inverse, share, wait in (
            (45056, 45056, Fraction(8, 13), Fraction(20, 13)),
            (2*640, 140*640, Fraction(112, 113), Fraction(434, 565))):
        dual = [share*forward*x - (1-share)*inverse*y
                for x, y in zip(delta["F"], delta["I"])]
        assert max(dual[1:]) == 0 and dual[0] == forward*(14-5*wait) == inverse*(8*wait-6)
        # Recompute both uniform and mixed costs at the attaining price.
        def priced(roles):
            return {k: (v[0]+wait*v[4], 0, 0, 0, 0) for k, v in roles.items()}

        values = []
        for rule in (six, four, dict(four, F=six["F"])):
            table = priced(rule)
            total = sum(weights[k]*v[0] for k, v in table.items())
            profile = critical(folder, table, (total, 0, 0, 0, 0))["unit"]
            values.append(profile.summed if forward == inverse else profile.critical)
        assert values[0] == values[1] == values[2] + dual[0]
        print("Hybrid ceiling, units over 1584 steps", CALLS*dual[0],
              "as percent of scalar unit visits", float(100*CALLS*dual[0]/230_414_886_974))


def audit(root):
    dispatch, weights = schedule()
    print("Dispatch", sha256(dispatch).hexdigest(), weights)
    signatures, fixed = {}, {}
    costs = {}
    for arm in ("S", "M", "F", "combined"):
        for factor, regs, code, high in linked(root/arm, dispatch, signatures, fixed):
            costs[arm, factor] = price(root/arm, code, regs, high, weights)
    assert len(signatures) == 8 and len(costs) == 6
    print("Column text digest", sha256(b"".join(bytes.fromhex(signatures[key])
                                               for key in sorted(signatures))).hexdigest())
    for factor in (1, 3):
        baseline = costs["S", factor][0]
        print("Carry", factor)
        for arm in "MF":
            trial = costs[arm, factor][0]
            unit, matrix, high, spacing, waits = [CALLS*(x-y) for x, y in zip(baseline, trial)]
            assert matrix < 0
            print(arm, "unit, matrix2, both2, spacing, waits saved", unit, unit+matrix,
                  unit+matrix+high, spacing, waits, "break-even matrix price with high at 1 / 2",
                  1-unit/matrix, 1-(unit+high)/matrix)
        compare({arm: costs[arm, factor][1] for arm in "SMF"})
    mix_bound(root/"M", costs, weights)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable verification")
    parser = ArgumentParser()
    parser.add_argument("root", type=Path)
    audit(parser.parse_args().root)
