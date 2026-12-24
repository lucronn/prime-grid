"""Count converged T4 warp paths for the linked parity and shifted GFN trials."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction as F
from pathlib import Path
import re

from gfn_discovery_direct_native import REFERENCE, audit as audit_reference
from gfn_discovery_direct_paths import (
    arrangements, fixed_paths, metrics, planes_for_reference, retimed, roles, seam, target,
)
from gfn_discovery_middle_native import HIGH, audit as audit_middle, profile
from gfn_discovery_middle_price import AXES, RELATIVE, reference_middle, scaled
from gfn_discovery_parity_native import MANIFESTS, check_sources, inspect
from gfn_skip_compact_weights import dot
from gfn_skip_counts import MIDDLE, instructions, opcode
from gfn_skip_root_stalls import controls


N = 1 << 21
EXIT_BLOCKS = (N+253)//254
WIDTH = 40*16


def schedule(folder):
    """Decode actual per-block lower and upper assignments before summing work."""
    text = (folder/"gfn_aligned_octet_dispatch.inc").read_text()
    blocks = [list(map(int, re.findall(r"\d+", row))) for row in re.findall(r"\{([^{}]+)\}", text)]
    assert len(blocks) == 40 and all(len(row) == 142 for row in blocks)
    return role_counts(blocks)


def role_counts(blocks):
    pairs = Counter()
    for b, row in enumerate(blocks):
        assert [w>>24 for w in row if w>>24 < 255] == (list(range(128)) if b >= 8 else [])
        for word in row:
            lower = ("idleI", "F", "I")[word & 3]
            tile = word >> 24
            upper = "idleC" if tile == 255 else "C" if tile else "B"
            pairs[lower, upper] += 1
    counts = Counter()
    for (lower, upper), count in pairs.items():
        counts[lower] += 16*count
        counts[upper] += 16*count
    assert counts["I"] == counts["F"] == MIDDLE == 45056
    assert counts["C"]+counts["B"] == 65536 and counts["B"] == 512
    counts["entry"] = 2*WIDTH
    return counts


def paths(code, timing):
    """Sum all three prices, retaining the three wholly padded output warps."""
    def through(last):
        t = timing[:last+1]
        return last+1, sum(x for x, _ in t), sum(bool(y) for _, y in t)

    end = code.index("EXIT")
    assert code[end+1] == "BRA "+hex(16*(end+1))
    if "@P0 EXIT" not in code:
        assert not any(opcode(s).startswith(("BRA", "CALL", "RET", "EXIT")) for s in code[:end])
        return through(end)
    early = code.index("@P0 EXIT")
    branch, = [s for s in code[:end] if opcode(s) == "BRA"]
    assert branch.startswith("@!P1 ") and code[target(branch)] == "BSYNC B0"
    assert target(branch)+2 == early and code[early-1] == "BAR.SYNC 0x0"
    tid, = [s.split()[1].rstrip(",") for s in code[:early] if s.startswith("S2R ") and s.endswith("SR_TID.X")]
    assert f"ISETP.NE.AND P1, PT, {tid}, RZ, PT" in code[:early]
    assert f"ISETP.LT.U32.OR P0, PT, {tid}, 0x2, P0" in code[:early]
    assert any("ISETP.GT.U32.AND P0" in s and "0x1fffff" in s for s in code[:early])
    # All warps have active nonzero lanes before the second barrier.
    # For writing, the last block's valid lanes are 2 through 129.
    assert N % 254 == 128
    short = (256-2-N%254)//32
    assert short == 3 and EXIT_BLOCKS == 8257
    print("Carry full, short", through(end), through(early))
    return tuple((8*EXIT_BLOCKS-short)*a+short*b for a, b in zip(through(end), through(early)))


def trial(folder):
    check_sources(folder.parent, folder.name)
    code, times = inspect(folder)
    return trial_costs(folder, code, times)


def trial_costs(folder, code, times, *, factor=None):
    """Price one multiplier, or require both to agree for a common price."""
    counts = schedule(folder)
    costs = metrics(folder)
    trace = seam.move(seam.work.make_plan(10, True)[0])
    middle, = [key for key in code if "middle" in key]
    table = {"middle": profile(code[middle], times[middle])[:3]}
    for key, body in code.items():
        if "columns" in key:
            table["I" if "ILb1" in key else "F"] = paths(body, times[key])
        if "pipeline" in key:
            routes = roles(body, False)
            for role in ("C", "seed", "skip"):
                ops = Counter(opcode(body[i]) for i in routes[role])
                assert ops["LDG.E.U8.SYS"] == (2+2*(role=="seed"))*(folder.name=="parity")
                assert ops["STG.E.U8.SYS"] == (folder.name=="parity")
    exits = {k: paths(v, times[k]) for k, v in code.items() if "direct_exit" in k}
    assert len(exits) == 2
    if factor is None:
        exit_cost, other = exits.values()
        assert exit_cost == other and scaled(costs, 1) == scaled(costs, 3)
        factor = 1
    else:
        assert factor in (1, 3)
        exit_cost, = [v for k, v in exits.items() if f"ILi{factor}E" in k]
    table["end"] = tuple(MIDDLE*(a+b)+c for a, b, c in zip(table["F"], table["I"], exit_cost))
    prices = [costs[factor, label] for label in AXES]
    table["sum"] = tuple(sum(counts[k]*v for k, v in p.items()) for p in prices)
    table["peak"] = tuple(WIDTH*retimed(trace, p) for p in prices)
    assert all(int(v) == v for row in table.values() for v in row)
    print(folder.name, table)
    return table, costs


def slice_work(table, length, mode, middle=None):
    if middle is None:
        middle = table["middle"]
    result = []
    for i in range(3):
        edge = table["end"][i]
        boundaries = length*edge if mode == "separate" else edge+(length-1)*table[mode][i]
        result.append(int(boundaries+length*MIDDLE*middle[i]))
    return tuple(result)


def percent(base, trial):
    return tuple(round(100*(1-y/x), 6) for x, y in zip(base, trial, strict=True))


def matched(root, previous, trials):
    """Check the optimized shift middles against the linked baseline on all seven kernels."""
    with redirect_stdout(None):
        comparisons = audit_middle(previous, "high", HIGH)
    old = previous/"original"
    shifted = root/"shift"
    original = instructions((old/"assembly.txt").read_text(), False, kernel_count=7)
    actual = instructions((shifted/"assembly.txt").read_text(), False, kernel_count=8)
    t, u = controls(old, original), controls(shifted, actual)
    assert all(actual[k] == v and t[k] == u[k] for k, v in original.items())
    assert comparisons["original"][:3] == trials["shift"]["middle"]
    for length in (32, 33):
        for mode in ("separate", "sum", "peak"):
            new = slice_work(trials["parity"], length, mode)
            base = slice_work(trials["shift"], length, mode)
            print(length, mode, base, new, "saving %", percent(base, new))
            if mode == "peak":
                for arm in ("fixed_mixed", "row_fixed_mixed"):
                    alt = slice_work(trials["shift"], length, mode, comparisons[arm][:3])
                    print(length, arm, "saving %", percent(alt, new))


def reference_bound(reference, table, costs):
    """Internal boundary plus middle only. V uses a different placement and exit."""
    with redirect_stdout(None):
        audit_reference(reference, REFERENCE)
        baseline = metrics(reference/REFERENCE[0])
        assert baseline == metrics(reference/REFERENCE[1])
        old = reference_middle(reference/REFERENCE[0])
        assert old == reference_middle(reference/REFERENCE[1])
    masks = {tuple(n>0 for n in v) for v in arrangements()}
    assert len(masks) == 213
    trace = seam.move(seam.work.make_plan(10, True)[0])
    extrema = {}
    for a in (1, 3):
        base = scaled(baseline, a)
        attempt = scaled(costs, a)
        rays = planes_for_reference(base)
        assert len(rays) == 12
        for weights in rays:
            original = {role: dot(v, weights) for role, v in base.items()}
            lower = min(fixed_paths(original, mask) for mask in masks)
            upper = retimed(trace, {role: dot(v, weights) for role, v in attempt.items()})
            for r in RELATIVE:
                factor = r*MIDDLE/WIDTH
                ratio = (F(upper, 16)+factor*dot(table["middle"], weights))/(
                    F(lower, 16)+factor*dot(old, weights))
                item = (ratio, a, weights)
                extrema[r] = max(extrema.get(r, item), item)
    for r, (ratio, a, weights) in extrema.items():
        print("V relative middle weight, binding multiplier, prices, ratio, saving %",
              r, a, weights, ratio, round(float(100*(1-ratio)), 8))


def traffic():
    """One sector per 32 bytes touched per warp instruction, before any cache reuse."""
    # Internal lanes 0,2,...,30 address 16 consecutive bytes in each half.
    # Bootstrap has a single such lane in each of 512 rows across the grid.
    internal = 3*N//32+2*512
    loads = stores = packed = 0
    for block in range(EXIT_BLOCKS):
        for lane in range(0, 256, 32):
            start = 254*block+lane-2
            first = (start % N)//2
            loads += 1+(first%32+15)//32
            packed += 1+(first%256+15)//256
            left, right = max(start,254*block), min(start+31,N-1)
            if right >= left:
                stores += right//32-left//32+1
    assert (internal, loads, stores, packed) == (197632, 97020, 127460, 69929)
    standalone = 2*loads+stores
    for n in (32, 33):
        avg = ((n-1)*internal+standalone)*32/n
        print("Length, sector bytes per step, nominal us at 320 GB/s, ideal packed saving us",
              n, round(avg, 4), round(avg/320000, 6), round((avg-N//4)/320000, 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable compiler and control-flow checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("shift_high", type=Path)
    parser.add_argument("reference", type=Path)
    args = parser.parse_args()
    results = {name: trial(args.root/name) for name in MANIFESTS}
    matched(args.root, args.shift_high, {arm: data[0] for arm, data in results.items()})
    reference_bound(args.reference, *results["parity"])
    traffic()
