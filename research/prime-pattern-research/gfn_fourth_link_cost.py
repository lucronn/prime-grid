"""Price matched 1,584-step intervals in linked sm_75 images, with one successful grid poll.

These totals count converged warp instructions, encoded issue distances and
dependency-wait sites. They do not estimate elapsed GPU time.
"""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from hashlib import sha256
from pathlib import Path
import re
from struct import pack

from gfn_discovery_direct_paths import target, visit
from gfn_discovery_middle_reuse_sass import ROW
from gfn_discovery_parity_work import paths as exterior, role_counts
from gfn_discovery_rotated_sass import SHAPES, WARPS, standalone
from gfn_discovery_rotated_schedule import exponent as fourth_exponent
from gfn_family_column import TABLE, MAPPED_TABLE
from gfn_family_column_connected import EXPECTED
from gfn_family_column_ordinal import MIDDLE_DIGEST
from gfn_family_column_pairs_audit import paths
from gfn_family_ordinal_link import rows
from gfn_family_ordinal_native import resident as base_resident
from gfn_family_spacing_launch import exponent, plan
from gfn_family_wide_native import tally
from gfn_fourth_link import panels, stage
from gfn_fourth_native import resources as screen_resources
from gfn_skip_counts import MIDDLE, instructions, opcode


LENGTH = 1584
BASE = (230_414_886_974, 489_359_784_594, 13_218_040_491)


def total(*terms):
    return tuple(sum(n*cost[i] for n, cost in terms) for i in range(3))


def dispatch(folder, images):
    """Verify both complete 40-block slots including padding, then decode slot 1."""
    payload = bytearray()
    for name, length in ((TABLE, 142), (MAPPED_TABLE, 143)):
        blocks = rows((folder/name).read_text())
        assert len(blocks) == 40
        for row in blocks:
            assert len(row) == length
            payload += pack("<152I", *row, *([0]*(152-length)))
    assert len(payload) == 48_640 and sum(image.count(payload) for image in images) == 1
    counts = role_counts([row[:142] for row in blocks])
    assert counts.pop("entry") == 1280
    counts["seed"] = counts.pop("B")//16
    counts["skip"] = 15*counts["seed"]
    assert counts.total() == 1280*142
    active = sum((row[-1] >> shift) & 15 != 15 for row in blocks for shift in (0, 4))
    assert active == 78
    return counts, active


def resources(folder, code):
    report = (folder/"resource.txt").read_text()
    log = (folder/"compiler.txt").read_text()
    assert "CONSTANT[3]:48640" in report and "48640 bytes cmem[3]" in log
    registers = {}
    for name in code:
        role, = [key for key in SHAPES if key in name]
        threads, shared, dynamic, blocks = SHAPES[role]
        row = re.search(rf"Function {name}:\s+REG:(\d+) STACK:(\d+) SHARED:(\d+) LOCAL:0\b", report)
        regs, stack, used = map(int, row.groups())
        entry, = [s for s in log.split("Compiling entry function '") if s.startswith(name+"' for 'sm_75'")]
        assert shared == used and f"Used {regs} registers" in entry
        assert re.findall(r"(\d+) bytes smem", entry) == ([str(shared)] if shared else [])
        assert blocks*(shared+dynamic) <= 65536 and blocks*threads <= 1024
        assert blocks*threads*((regs+7)//8*8) <= 65536
        frame = re.search(r"(\d+) bytes stack frame, (\d+) bytes spill stores, (\d+) bytes spill loads", entry)
        spills = tuple(map(int, frame.groups()))
        assert stack == spills[0]
        if folder.name == "split" and role == "middle":
            assert spills == (16, 16, 16)
            print("Reject split middle, frame/store/load bytes", spills)
        else:
            assert spills == (0, 0, 0)
        registers.setdefault(role, []).append(regs)
    print(folder.name, "registers", registers)


def native(folder, *, screen_count=5, check_screen=screen_resources):
    screen = folder.name == "screen"
    count = screen_count if screen else 7
    listing = (folder/"assembly.txt").read_text()
    code = instructions(listing, False, kernel_count=count)
    assert code == instructions((folder/"second.txt").read_text(), True, kernel_count=count)
    images = [f.read_bytes() for f in folder.glob("*.cubin")]
    assert len(images) == (1 if screen else 3)
    timing, digests = {}, {}
    for block in listing.split("Function : ")[1:]:
        name = block.split()[0]
        records = ROW.findall(block)
        assert len(records) == len(code[name])
        blob = b"".join(pack("<QQ", int(lo, 16), int(hi, 16)) for _, _, lo, hi in records)
        assert sum(image.count(blob) for image in images) == 1
        digests[name] = sha256(blob).hexdigest()
        timing[name] = [(int(hi, 16) >> 41 & 15, int(hi, 16) >> 52 & 63) for _, _, _, hi in records]
    if screen:
        check_screen(folder, code)
        return
    resources(folder, code)
    return code, timing, digests, dispatch(folder, images)


def preload(code, timing, active):
    """Union the PCs reached by all lanes of a warp before reconvergence at 52."""
    branches = [6, 17, 21, 29, 31, 33, 36, 39, 42]
    assert [i for i, s in enumerate(code[:61]) if opcode(s) == "BRA"] == branches
    assert [target(code[i]) for i in branches] == [52, 52, 43, 40, 37, 52, 52, 52, 52]
    # NVCC can interchange the independent uniform move and lane test.
    lane_test = 23
    if code[23] == "UMOV UR4, URZ":
        assert code[24] == "ISETP.GE.AND P0, PT, R6, 0x33, PT"
        lane_test = 24
    assert [code[i].split(", ")[-2] for i in (5, 16, 20, lane_test, 30, 32)] == [
        "0x280", "0xf", "0x23", "0x33", "0x3b", "0xed"]
    assert code[25].endswith(", -0x40, RZ") and code[52] == "BSYNC B0"

    def lane_path(lane):
        if lane < 35:
            jumps = [21]
        elif lane < 51:
            jumps = [29]
        elif lane < 59:
            jumps = [31]
        elif 64 <= lane < 64+238:
            jumps = []
        else:
            jumps = [33]
        return visit(code, 0, 61, jumps)

    visits = Counter()
    for start in range(0, 320, 32):
        warp = set().union(*(lane_path(i) for i in range(start, start+32)))
        visits.update(warp)
    # Warp 1 also reaches the unsigned twin bounds test via lanes 59 to 63.
    assert [visits[i] for i in (21, 29, 31, 33, 34, 37, 40, 43, 52)] == [10, 9, 9, 9, 8, 1, 1, 2, 10]
    return total((active, tally(list(visits.elements()), timing)),
                 ((80-active)*10, tally(visit(code, 0, 61, [17]), timing)),
                 (40*12, tally(visit(code, 0, 61, [6]), timing)))


def fourth_resident(code, timing, counts, active):
    routes, start = paths(code)
    end = routes["F"][-1]
    assert start == 125 and routes.keys() == counts.keys()
    assert [i for i, s in enumerate(code) if s.startswith("LDC ")] == [12, 130]
    assert [target(code[i]) for i in (62, 71, 78, 112, 117, 120, end+8)] == [
        start, 75, 119, 119, 106, 124, 61]
    assert code[end+3] == "@P0 EXIT"
    assert [i for i, s in enumerate(code[:start]) if s == "BAR.SYNC 0x0"] == [53, 75, 124]
    # The CTA's first warp covers both paths of the grid synchronization.
    common = visit(code, 63, start, [78])
    leader = visit(code, 63, start, [112])
    assert set(leader)-set(common) == set(range(79, 113))
    work = {key: tally(path, timing) for key, path in routes.items()}
    return total((1, preload(code, timing, active)),
                 (1280*142, tally([61, 62, end+1, end+2, end+3], timing)),
                 (1280*141, tally(range(end+4, end+9), timing)),
                 (40*141, tally(31*common+leader, timing)),
                 *((n, work[key]) for key, n in counts.items()))


def split_middle(code, timing):
    assert code[6] == "S2UR UR13, SR_CTAID.Y"
    assert code[77] == "UISETP.GE.U32.AND UP1, UPT, UR13, 0x5, UPT"
    assert code[83] == "PLOP3.LUT P0, PT, PT, PT, UP1, 0x80, 0x0"
    assert code[109] == "@!P0 BRA 0x50b0" and target(code[109]) == 1291
    assert [i for i, s in enumerate(code) if opcode(s) == "EXIT"] == [1290, 2595]
    s = visit(code, 0, 2595, [109])+[2595]
    t = visit(code, 0, 1290, [])+[1290]
    local = [i for i, line in enumerate(code) if opcode(line).startswith(("LDL", "STL"))]
    assert len(local) == 4 and set(local) <= set(s) and not set(local).intersection(t)
    print("split middle S and T per warp", tally(s, timing), tally(t, timing))
    return total((WARPS["S"], tally(s, timing)), (WARPS["T"], tally(t, timing)))


def profile(folder, *, middle_cost=None):
    code, times, digests, schedule = native(folder)
    base = folder.name == "base"
    data = {}
    for name, body in code.items():
        timing = times[name]
        if "middle" in name:
            middle_hash = digests[name]
            if base:
                assert middle_hash == MIDDLE_DIGEST
            if middle_cost is not None:
                data["middle"] = middle_cost(body, timing)
            elif folder.name == "split":
                data["middle"] = split_middle(body, timing)
            else:
                mode = "reference" if base else "negate"
                data["middle"] = standalone(body, timing, "middle", mode)[:3]
        elif "columns" in name:
            data["I" if "ILb1" in name else "F"] = exterior(body, timing)
        else:
            factor = re.search(r"ILi([13])E", name)[1]
            if "pipeline" in name:
                if base:
                    assert digests[name] == EXPECTED["S"+factor]
                    data["resident"+factor] = base_resident(folder, body, timing, False)[0]
                else:
                    data["resident"+factor] = fourth_resident(body, timing, *schedule)
            else:
                assert "direct_exit" in name
                with redirect_stdout(None):
                    data["exit"+factor] = exterior(body, timing)
    print(folder.name, "middle digest", middle_hash, "interval components", data)
    return data, middle_hash


def interval(data, threes, last):
    """Count interior multipliers separately from the final standalone carry."""
    return total((LENGTH, data["middle"]), (MIDDLE, data["F"]), (MIDDLE, data["I"]),
                 (LENGTH-1-threes, data["resident1"]), (threes, data["resident3"]),
                 (1, data["exit"+str(last)]))


def cases():
    for n in (0, LENGTH-1):
        for last in (1, 3):
            yield "corner", n, last
    for label, bits, counts in (("484", exponent(plan().radix).digits(2)[29:], (800, 812)),
                                ("public", fourth_exponent()[29:], (762, 763))):
        for index, count in enumerate(counts):
            section = bits[index*LENGTH:(index+1)*LENGTH]
            assert len(section) == LENGTH and section.count("1") == count
            yield label, section[:-1].count("1"), 1+2*int(section[-1])


def audit(root):
    stage(root, False)
    native(root/"screen")
    profiles = {name: profile(root/name) for name in panels()}
    assert profiles["public"] == profiles["low"] == profiles["high"]
    base, fourth, split = [profiles[name][0] for name in ("base", "public", "split")]
    assert all(split[k] == v for k, v in fourth.items() if k != "middle")
    print("Visits, spacing and wait sites. One poll per rendezvous.")
    for label, n, last in cases():
        baseline = interval(base, n, last)
        assert baseline == BASE
        trial = interval(fourth, n, last)
        change = tuple(b/a-1 for a, b in zip(baseline, trial, strict=True))
        # Sensitivity only. Include the mixed arithmetic and late screen
        # of gfn_family_fourth.md, keeping all other costs fixed.
        required = [(73_757.684*x-170.409)/2_322.592628 for x in change[:2]]
        print(label, n, last, "fourth", trial, "change", [f"{x:+.8%}" for x in change],
              "break-even screen cuts if proportional", [f"{x:+.8%}" for x in required],
              "rejected split", interval(split, n, last))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable disassembly checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    audit(parser.parse_args().root.resolve())
