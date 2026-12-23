"""Cross-check linked T4 paths for the 130-epoch fixed-field schedule."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path
import re
from struct import pack

from gfn_discovery_direct_paths import target, visit
from gfn_family_column_forty import (
    REFERENCE, block_cost, compress, costs, dispatch, line_touches, shared, whole,
)
from gfn_family_column_forty_native import stage
from gfn_family_column_pairs import address
from gfn_family_column_pairs_audit import EXPECTED, identify, scratch_addresses, verify
from gfn_family_wide_native import tally
from gfn_skip_counts import opcode


IMAGES = {
    "fixed": "3f982595ae29162b161fd487f1ded2fc2f22d6d58f039ee114c063479a012138",
    "paired": "46e89ab1479b09962f70d405366acb53809745861228b5a673f86f4126c9ab6f",
    "offset": "505f51144c0e120874e3f413946545b4fc9e66c08934dd263c7746159b8b77ea",
}
ENDPOINTS = {
    "below": "8b4fc7ee17d7e0760c14e8ef4af3f001c56c2100ff0558f2553a080687616c20",
    "above": "c02495930a9f0892721689af4c49cf6b6c6759ec9863ac8b10fa200eff0a6bc1",
}


def paths(lines, mode):
    """One completed grid poll. Count both arms issued by partially active warps."""
    header, wide, inv, end = {
        "fixed": (58, 1727, 2317, 2948),
        "paired": (60, 1729, 2282, 2868),
        "offset": (60, 1726, 2276, 2859),
    }[mode]
    start = header+64
    narrow = start+663
    branches = {i: target(s) for i, s in enumerate(lines)
                if opcode(s) == "BRA" and s.startswith("@")}
    assert branches == {
        9:14, 17:41, 20:32, 23:41, header+1:start, header+4:end+10,
        header+17:header+58, header+51:header+58, start+3:wide, start+5:narrow,
        start+8:end, start+12:start+258, start+17:start+249, start+150:start+249,
        narrow+2:end, wide+4:inv, wide+6:end,
    }
    assert lines[end] == "BSYNC B0" and lines[end+3] == "@P0 EXIT"
    assert "0x82" in lines[end+2] and target(lines[end+8]) == header
    assert [i for i, s in enumerate(lines[:start]) if s == "BAR.SYNC 0x0"] == [
        43, header+14, header+63]
    assert all(token in lines[i] for i,token in (
        (4, "0x4, PT"), (6, "0x13f, PT"), (18, "0x23, PT"), (22, "0xed, PT"),
        (narrow, "0x7e,"), (narrow+1, "0x2ff,"), (wide+2, "0x7f,"), (wide+5, "0x2,")))
    jumps = {
        "I":[start+3, wide+4], "F":[start+3], "idleI":[start+3, wide+6],
        "N":[start+5], "idleN":[start+5, narrow+2], "idleC":[start+8],
        "C":[start+12], "seed":[], "skip":[start+17],
    }
    routes = {k:visit(lines, start, end+1, j) for k,j in jumps.items()}
    for role, path in routes.items():
        seq = [lines[i] for i in path]
        ops = Counter(map(opcode, seq))
        if role in ("I", "F", "N"):
            assert ops["LDG.E.SYS"] == ops["STG.E.SYS"] == 16
            assert ops["BAR.SYNC"] == 1 and ops["SHFL.BFLY"] == 8
            barrier = "BAR.SYNC 0x3, 0x100" if role == "N" else "BAR.SYNC 0x1, 0x200"
            assert (seq.index(barrier) > next(i for i,s in enumerate(seq)
                                             if s.startswith("SHFL."))) == (role == "F")
        elif role in ("seed", "skip", "C"):
            assert ops["STG.E.SYS"] == 11 and ops["STG.E.U8.SYS"] == 1
            assert seq.count("BAR.SYNC 0x2, 0x200") == int(role != "C")
            assert ops["SHFL.IDX"] == (7 if role == "seed" else 1)
        else:
            assert not ops["STG.E.SYS"] and not ops["BAR.SYNC"]
    jump, = [i for i in routes["N"] if opcode(lines[i]) == "BRA.CONV"]
    assert target(lines[jump]) == jump+307
    assert all(target(lines[i]) > end for path in routes.values() for i in path
               if opcode(lines[i]) == "BRA.DIV")

    # 35 single-root lanes and 238 twin-root lanes. Warp 1 takes both paths.
    setup = [*range(10), *range(14,18), *range(41,header)]*32
    setup += list(range(18,21))*10 + list(range(21,24))*9
    setup += list(range(24,32))*8 + list(range(32,41))*2
    routes["first"] = setup
    routes["other"] = setup + list(range(10,14))*32
    assert [target(lines[header+j])-header for j in (10,56,59)] == [14,45,63]
    common = [*range(2,11), *range(14,18), 58,59,63]
    routes["grid"] = [header+j for j in common*32 + list(range(18,52))]
    routes["spin"] = [header+j for j in (*range(52,57), *range(45,52))]
    routes["loop"] = [header,header+1]*130 + list(range(end+1,end+9))*129 + list(range(end+1,end+4))
    return routes


def scratch(lines, routes, role):
    """Check each vector of physical scratch word offsets against the mathematical mapping."""
    path = routes[role]
    narrow = role == "N"
    begin, end = (32768,49152) if narrow else (0,32768)
    first, stop = (512,768) if narrow else (0,512)
    header = target(lines[path[-1]+8])
    setup = [lines[3], *lines[42:header]]
    assert setup[0].endswith("SR_TID.X")
    sequence = [(s,False) for s in setup]
    barrier, = [i for i in path if opcode(lines[i]) == "BAR.SYNC"]
    for i in path:
        s = lines[i]
        active = False
        if s.startswith(("LDS.", "STS")):
            disp = re.search(r"[+\[](0x[0-9a-f]+)\]", s)
            active = not disp or int(disp[1],16) < 49152
            if active:
                assert s.startswith("STS") == (i < barrier)
        if s.startswith("SHFL.BFLY"):
            assert s.endswith(", 0x10, 0x1f")
        sequence.append((s,active))
    actual = scratch_addresses(sequence, first, stop, begin, end)
    expected = Counter()
    inverse = role != "F"
    for outer in (False, True):
        width = 2 if outer and not narrow else 1
        for digit in range(0,16,width):
            if narrow:
                lanes = [p ^ ((p & 8)*53) for p in range(256)]
                vector = [8192+compress(address("S",outer,True,u,digit)) for u in lanes]
            else:
                vector = [address("P",outer,inverse,u,digit) for u in range(512)]
            expected[outer != inverse, width, pack(f"<{len(vector)}I", *vector)] += 1
    assert actual == expected, (role, len(actual-expected))
    return actual.total()*(stop-first)


def price(rows, metrics, peak, i):
    unit = {name: values[i] for name,values in metrics.items()}
    setup = 4*unit["first"] + 36*unit["other"]
    if peak:
        setup = 40*max(unit["first"],unit["other"])
    cost = setup + 129*40*unit["grid"] + 1280*unit["loop"]
    cost += sum(block_cost(row, unit, peak) for row in rows)
    return whole(cost, i)


def trace(root, mode, case, control):
    stage(root, False, mode, case)
    folder = root/f"{case}_{mode}"
    digest = IMAGES[mode] if case == "484" else ENDPOINTS[case]
    assert sha256((folder/"square.cubin").read_bytes()).hexdigest() == digest
    profiles, regs, code, timings = verify(folder, resident_constant="0000008000000000")
    assert all(profiles[k]["digest"] == control[k] for k in ("K1","K3"))
    assert regs["S1"] == regs["S3"] <= 64
    variants = []
    checked = 0
    for symbol, lines in code.items():
        if identify(symbol) in ("S1","S3"):
            route = paths(lines, mode)
            if mode == "offset":
                checked += sum(scratch(lines, route, k) for k in ("I", "F", "N"))
            variants.append({k:tally(v,timings[symbol]) for k,v in route.items()})
    if mode == "offset":
        assert checked == 65536
        print("Matched physical scratch starts", checked)
    metrics, check = variants
    assert metrics == check
    print(case, mode, regs["S1"], metrics)
    return metrics


def audit(rows, metrics):
    totals = []
    for peak in (False, True):
        result = tuple(price(rows, metrics, peak, i) for i in range(3))
        savings = tuple(round(100*(old-new)/old,6)
                        for old,new in zip(REFERENCE[peak],result,strict=True))
        print("Peak" if peak else "Aggregate", result, "saving %", savings)
        totals.append(result)
    return totals


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable verification assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("control", type=Path)
    parser.add_argument("fixed", type=Path)
    parser.add_argument("paired", type=Path)
    parser.add_argument("endpoints", type=Path)
    parser.add_argument("controls", type=Path)
    args = parser.parse_args()
    rows = dispatch()
    shared()
    line_touches(rows)
    costs(args.control, rows)
    survivors = {}
    records = {}
    for mode in IMAGES:
        records[mode] = trace(args.fixed if mode == "fixed" else args.paired, mode, "484", EXPECTED)
        total = audit(rows, records[mode])
        passed = all(total[p][i] < REFERENCE[p][i] for i in (0,1) for p in (0,1))
        if passed and total[1][2] <= REFERENCE[1][2]:
            survivors[mode] = total[0][1], total[1][1]
    winner = min(survivors, key=survivors.get, default=None)
    print("Eligible", survivors, "selected", winner)
    assert winner == "offset"
    for case in ENDPOINTS:
        profiles, _, _, _ = verify(args.controls/f"{case}_S")
        control = {k:v["digest"] for k,v in profiles.items()}
        assert trace(args.endpoints, winner, case, control) == records[winner]
