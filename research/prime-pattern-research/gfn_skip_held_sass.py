"""Trace the three held-tile variants and compare full sm_75 intervals against Wings."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path

import gfn_skip_both_sass as both
import gfn_skip_front_sass as front
import gfn_skip_held as held
from gfn_skip_counts import CARRIES, COLUMNS, TILES, opcode, verified
from gfn_skip_divide8_sass import occupancy
from gfn_skip_root_stalls import controls, supports, walk
from gfn_skip_slope_counts import target


PIN = "7b774ab920d9de2f47e958a6013476408508e5fad070c32c864ea6cf9609e19c"
BOOT_GATES = {
    "tap": (147, 184, 197, 334),
    "raw": (201, 219, 227, 389),
    "slot": (149, 215, 223, 381),
    "three": (201, 219, 227, 389),
    "tip": (201, 219, 227, 389),
    "cycle": (148, 214, 222, 380),
    "flat": (148, 214, 222, 380),
}


def check_files(root):
    """Bind all generated sources and both cubins at each radix, in generator order."""
    pin = sha256()
    for arm in held.ARMS:
        for point in held.moved.POINTS:
            folder = root/f"{arm}_{point}"
            data = held.sources(arm, point)
            assert all((folder/name).read_bytes() == body.encode() for name, body in data.items())
            assert (folder/"exit.cu").read_text() == front.prior.EXIT
            pin.update(held.moved.fingerprint(data).encode())
            for name in ("square.cubin", "exit.cubin"):
                pin.update(sha256((folder/name).read_bytes()).digest())
    assert pin.hexdigest() == PIN
    print("Held source and cubin digest", pin.hexdigest())


def carry_paths(code, arm, start, end, helper):
    """Follow the regular carry and the separately selected held tile."""
    route = code.copy()
    if arm == "slot":
        assert code[467] == "ISETP.NE.AND P0, PT, R0, 0x80, PT"
        assert code[470] == "BSSY B1, 0x1e80" and code[487] == "BSYNC B1"
        assert code[476] == "@!P0 BRA 0x1e70" and target(code[476]) == 487
        assert all(" P0," not in s for s in code[468:476])
        # Keep the two convergence sites and the predicated branch in the count.
        route[470] = route[476] = route[487] = "NOP"
    regular = walk(route, start, end, helper)
    last = regular
    if arm == "slot":
        route[476] = "BRA "+code[476].split()[-1]
        last = walk(route, start, end, helper)
        assert last == [pc for pc in regular if not 477 <= pc < 487]
        assert len(last) == len(regular)-10

    for path in (regular, last):
        ops = Counter(opcode(code[i]) for i in path)
        assert ops["SHFL.IDX"] == 1 and ops["STG.E.SYS"] == 11
        assert ops["CALL.REL.NOINC"] == 2*helper
        loads = [code[i] for i in path if opcode(code[i]).startswith("LDS")]
        assert all(s.startswith("LDS.U") for s in loads)
        widths = tuple(ops[k] for k in ("LDS.U", "LDS.U.64", "LDS.U.128"))
        assert sum(widths) == len(loads)
        assert widths == ((6, 18, 2) if arm == "tap" else (6, 14, 4))
        assert sum(n*w for n, w in zip(widths, (4, 8, 16), strict=True)) == 200
    return len(regular), len(last)


def ring(code, arm, helper, middle):
    """Price all 130 epochs, omitting the body of grid.sync() on both sides."""
    entry = 96 if arm == "tap" else 94
    first = target(code[28])
    assert first == (92 if arm == "tap" else 91)
    assert code[27].startswith("ISETP.NE.AND")
    assert not any(opcode(s).startswith(("BRA", "EXIT", "CALL")) for s in code[:27])
    dispatch, end, carry, join = (target(code[entry+k]) for k in (0, 3, 5, 7))
    assert [opcode(code[entry+k]) for k in range(8)] == [
        "BRA", "IADD3", "ISETP.GT.U32.AND", "BRA", "ISETP.NE.AND", "BRA", "ISETP.GT.AND", "BRA"]
    assert [opcode(s) for s in code[end:end+9]] == [
        "BSYNC", "IADD3", "ISETP.GE.U32.AND", "EXIT", "VOTE.ANY",
        "YIELD", "VOTEU.ANY", "LOP3.LUT", "BRA.U"]
    assert code[end+2].endswith("0x82, PT") and target(code[end+8]) == 27
    common = entry-first+2  # Includes branch to columns and BSYNC on return.
    branches = [pc for pc in range(dispatch, dispatch+24) if opcode(code[pc]) == "BRA"]
    inverse, held_tile, leave = (target(code[pc]) for pc in branches)
    forward = branches[-1]+1
    assert join < carry < dispatch < forward < held_tile < inverse < end == leave
    fx, hx, ix = fees = tuple(pc-dispatch+1 for pc in reversed(branches))
    assert fees == ((18, 16, 12) if arm == "tap" else (15, 13, 10))

    # The first warp traverses the partial-lane initialization and odd-lane
    # correction. Keep its sync converged under both regular-loop routes.
    begin = entry+8
    gates = tuple(pc for pc in range(begin, join) if opcode(code[pc]) == "BRA")
    assert gates == BOOT_GATES[arm] and target(code[gates[-1]]) == join
    assert all(code[target(code[pc])] == "BSYNC B1" for pc in gates[:-1])
    sync, = [pc for pc in range(begin, join) if opcode(code[pc]) == "BRA.CONV"]
    assert target(code[sync]) == sync+4 and opcode(code[sync+3]) == "CALL.REL.NOINC"
    bootstrap = join-begin-3
    shared = carry-join
    assert shared == 5 and code[join:carry].count("BAR.SYNC 0x0") == 1

    regular, last = carry_paths(code, arm, carry, end, helper)
    columns = []
    for start in (forward, held_tile, inverse):
        path = walk(code, start, end, helper)
        ops = Counter(opcode(code[pc]) for pc in path)
        assert ops["BAR.SYNC"] == 1 and ops["SHFL.BFLY"] == 8 and ops["STG.E.SYS"] == 16
        assert ops["CALL.REL.NOINC"] == 8*helper
        columns.append(len(path))
    f, h, i = columns
    initial = 27+5*130+5*129
    total = middle+front.WARPS*initial
    placements = supports()
    peaks = [middle+40*32*initial]*len(placements)
    for epoch, repeat in ((0, 1), (1, 1), (2, 125), (127, 1), (128, 1), (129, 1)):
        inv = i+ix if epoch < 127 else fx
        out = h+hx if epoch == 0 else (fx if epoch == 1 else f+fx)
        active = last if epoch == 128 else regular
        advance = active+5 if 1 <= epoch <= 128 else 3
        loads = {r: 16*(common+v) for r, v in zip("IFC", (inv, out, advance), strict=True)}
        if epoch == 1:
            loads["C"] += 16*(2+shared)+bootstrap
        total += repeat*(22*loads["I"]+22*loads["F"]+32*loads["C"])
        for j, pairs in enumerate(placements):
            peaks[j] += 40*repeat*max(sum(loads[r] for r in pair) for pair in pairs)

    # Cross-check the aggregate by counting each arithmetic role separately.
    expected = middle+front.WARPS*(initial+130*common)
    expected += COLUMNS*(TILES*f+h+(TILES-1)*i+(TILES+4)*fx+hx+(TILES-1)*ix)
    expected += CARRIES*((TILES-1)*regular+last+TILES*5+2*3+2+shared)+32*bootstrap
    assert expected == total
    result = total, tuple(peaks)
    if arm == "tap":
        parts, _ = front.ring(code, "both", helper)
        assert result == both.price(parts, middle, revised=True)
    details = (regular, last, f, h, i), fees, common, bootstrap, shared
    return result, details


def boundary_counts(folder):
    """Pin both listings and include all three ordinary transforms at the exit."""
    kernels = verified(folder)
    controls(folder, kernels)
    transforms = {}
    for name, code in kernels.items():
        occupancy(folder, name)
        if "pipeline" in name:
            continue
        phase = "middle" if "6middle" in name else ("inverse" if "ILb1E" in name else "forward")
        transforms[phase] = sum(
            n*front.ordinary.PER_FIELD*len(front.ordinary.trace(code, phase, True, group == "S"))
            for group, n in front.ordinary.GROUPS.items())
    assert len(transforms) == 3
    exits = {a: v+sum(transforms.values()) for a, v in front.prior.exits(folder, True).items()}
    return kernels, transforms["middle"], exits


def audit(folder, arm):
    kernels, middle, exits = boundary_counts(folder)
    prices, details = {}, {}
    for name, code in kernels.items():
        if "pipeline" in name:
            a = int(name.split("ILi")[1][0])
            for helper in (False, True):
                prices[a, helper], details[a, helper] = ring(code, arm, helper, middle)
    assert prices.keys() == {(a, h) for a in (1, 3) for h in (False, True)}
    assert exits.keys() == {1, 3}
    return (prices, exits), details


def compare(root, previous):
    check_files(root)
    front.prior.check_files(previous)
    one, four = [both.control(previous/f"wings_{point}") for point in ("one", "four")]
    assert one == four
    for arm in held.ARMS:
        current, details = audit(root/f"{arm}_one", arm)
        assert audit(root/f"{arm}_four", arm) == (current, details)
        prices, exits = current
        print(arm, "exit", exits, "regular and last carry shared bytes/lane", 200)
        for key, (total, peaks) in sorted(prices.items()):
            print(arm, key, "C/last/F/H/I, dispatch F/H/I, common, bootstrap, shared", *details[key],
                  "aggregate and peak range", total, min(peaks), max(peaks))
        for label, bits in (("one", bin(front.top_bits("one"))[2:][29:1613]),
                            ("four", bin(front.top_bits("four"))[2:][29:1613]), ("plain", "0"*1537)):
            assert (len(bits), bits.count("1"), bits[-1]) == {
                "one": (1584, 784, "1"), "four": (1584, 796, "0"), "plain": (1537, 0, "0")}[label]
            old = front.interval(one, bits, False)
            direct = front.interval(current, bits, False)
            helper = front.interval(current, bits, True)
            both.report(f"{arm} {label} direct", old, direct)
            both.report(f"{arm} {label} helpers", front.interval(one, bits, True), helper)
            both.report(f"{arm} {label} revised helpers only", old, helper)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable native assembly checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    cli.add_argument("previous", type=Path)
    args = cli.parse_args()
    compare(args.root, args.previous)
