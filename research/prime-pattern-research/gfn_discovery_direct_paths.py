"""Reconstruct native role visits, encoded issue distance and wait-site peaks."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import gcd
from pathlib import Path

from gfn_aligned_octet_dispatch import arrangements, fixed_paths
from gfn_discovery_direct_native import CASES, REFERENCE, audit
from gfn_discovery_direct_price import PAIRING, retimed, seam
from gfn_skip_counts import instructions, opcode
from gfn_skip_compact_weights import AXES, dot
from gfn_skip_root_stalls import controls


def planes_for_reference(control):
    """Subdivide for all five types of epoch on all V placements."""
    planes = set(AXES)
    for x, y, z in (("I", "H", "idle0"), ("I", "idleI", "B"), ("I", "F", "C"),
                    ("idleI", "F", "C"), ("idleI", "F", "idleC")):
        rows = {tuple(sum(control[r][i] for r in role) for i in range(3))
                for role in ((x, x), (y, y), (z, z), (x, y), (x, z), (y, z), (x,), (y,), (z,))}
        for a, b in combinations(sorted(rows), 2):
            diff = tuple(u-v for u, v in zip(a, b, strict=True))
            if min(diff) < 0 < max(diff):
                planes.add(tuple(t//gcd(*diff) for t in diff))
    rays = set()
    for (a, b, c), (d, e, f) in combinations(planes, 2):
        cross = (b*f-c*e, c*d-a*f, a*e-b*d)
        divisor = gcd(*cross)
        if divisor and not min(cross) < 0 < max(cross):
            rays.add(tuple(abs(t)//divisor for t in cross))
    assert set(AXES) <= rays
    return rays


def joint(records, masks, trace):
    """The numerator is convex on every cone where the denominator is linear."""
    worst = {}
    for a in (1, 3):
        tables = {}
        for label, profile in records.items():
            tables[label] = {role: tuple(int(16*profile[a, key][role])
                                        for key in ("visits", "spacing", "waits"))
                             for role in profile[a, "visits"]}
        rays = planes_for_reference(tables["v_one"])
        print("Multiplier, price rays, placement masks", a, len(rays), len(masks))
        for weights in rays:
            price = {k: dot(row, weights) for k, row in tables["v_one"].items()}
            minimum = min(fixed_paths(price, mask) for mask in masks)
            for label, table in tables.items():
                if label in REFERENCE:
                    continue
                trial = retimed(trace, {k: dot(row, weights) for k, row in table.items()})
                arm = label.split("_")[0]
                item = (Fraction(trial, minimum), label, a, weights)
                worst[arm] = max(worst.get(arm, item), item)
    for arm, (ratio, name, a, weights) in worst.items():
        assert ratio < 1
        print("Worst ratio, arm, multiplier, weights, savings %", ratio, name, a, weights,
              round(100*float(1-ratio), 9))
        if arm == "shift":
            for hurdle in (209.664702, 209.151021):
                need = hurdle+115.020900+12*1.395411
                print("Required share %, ordinary / trial wait stress",
                      *(round(100*(need+charge)/(4999.562*float(1-ratio)), 7)
                        for charge in (0, 141*.660279)))


def target(line):
    address = int(line.split()[-1], 16)
    assert address % 16 == 0
    return address//16


def visit(code, start, stop, jumps):
    """Follow a warp-uniform path. At the seed fork count the issued odd-lane sites."""
    path = []
    pc = start
    while pc != stop:
        assert start <= pc < stop and len(path) < stop-start
        path.append(pc)
        line = code[pc]
        op = opcode(line)
        if op == "BRA.CONV" or (op == "BRA" and (pc in jumps or not line.startswith("@"))):
            pc = target(line)
        else:
            assert not op.startswith(("CALL", "RET", "EXIT", "JMP", "BRX"))
            pc += 1
    assert set(jumps) <= set(path)
    return path


def roles(code, fixed, *, variable=None):
    branches = {i: target(s) for i, s in enumerate(code) if i > 80 and s.startswith("@")
                and opcode(s) == "BRA"}
    if fixed:
        assert branches == {85: 1270, 88: 3682, 90: 591, 92: 589, 245: 589,
                            1279: 2878, 1282: 2091, 1284: 3682}
        start, stop, header, epochs = 84, 3682, 20, 130
        route = {"I": [85, 1279], "H": [85, 1282], "F": [85], "idleI": [85, 1284],
                 "C": [90], "idleC": [88], "seed": [], "skip": [92]}
    else:
        # The parity, linear and paired builds use different prologue lengths.
        dispatch = min(branches)
        action_register = {81: "R7", 82: "R4", 83: "R4", 84: "R5", 85: "R9"}
        assert dispatch in action_register
        start, stop, header, epochs = dispatch-7, branches[dispatch+2]+1, dispatch-73, 142
        column, seed_end, warp_end = branches[dispatch], branches[dispatch+7], branches[dispatch+12]
        assert code[stop-1] == "BSYNC B0" and code[seed_end] == "BSYNC B1"
        assert code[warp_end] == "BSYNC B2"
        odd_test, = [i for i in branches if dispatch+12 < i < warp_end]
        # The front-weighted version also branches on the field at each end.
        field_tests = [1226, 1437] if dispatch == 85 else []
        assert bool(field_tests) == (variable is not None)
        assert sorted(branches) == [dispatch, dispatch+2, dispatch+7, dispatch+12,
                                    odd_test, column+8, column+10, *field_tests]
        assert branches[odd_test] == warp_end and branches[column+10] == stop-1
        operand = action_register[dispatch]
        # Removing the parity tag shifts the dispatch word and its action up one register.
        if dispatch in (81, 82) and code[column] == "LOP3.LUT R8, R7, 0x3, RZ, 0xc0, !PT":
            assert code[dispatch-1] == "LDC R7, c[0x3][R7]"
            operand, start, header = "R8", 74, 8
        # The linked K/N/B image keeps the action in R7 at dispatch 82
        # and hoists an extra address operation into the epoch prologue.
        if dispatch == 82 and code[column] == "LOP3.LUT R7, R6, 0x3, RZ, 0xc0, !PT":
            operand, start, header = "R7", 74, 8
        if dispatch == 82:
            for source in ("R5", "R7"):
                if code[column] == f"LOP3.LUT R0, {source}, 0x3, RZ, 0xc0, !PT":
                    assert code[dispatch-1] == f"LDC {source}, c[0x3][{source}]"
                    operand = "R0"
        assert f"ISETP.NE.AND P0, PT, {operand}, 0x1, PT" in code[column:column+8]
        assert code[column+9] == f"ISETP.NE.AND P0, PT, {operand}, 0x2, PT"
        route = {"I": [dispatch], "F": [dispatch, column+8], "idleI": [dispatch, column+10],
                 "C": [dispatch+7], "idleC": [dispatch+2], "seed": [], "skip": [dispatch+12]}
        if variable:
            route["I"].append(field_tests[0])
            route["F"].append(field_tests[1])
    assert target(code[header+1]) == start and opcode(code[stop+2]) == "EXIT"
    assert opcode(code[stop+7]) == "BRA.U" and target(code[stop+7]) == header
    paths = {key: visit(code, start, stop, jumps) for key, jumps in route.items()}
    for key, path in paths.items():
        ops = Counter(opcode(code[i]) for i in path)
        stores = ops["STG.E.SYS"]
        if key in ("H", "I", "F"):
            assert stores == 16 and ops["SHFL.BFLY"] == 8 and ops["BAR.SYNC"] == 1
            assert (next(i for i in path if opcode(code[i]) == "SHFL.BFLY") <
                    next(i for i in path if opcode(code[i]) == "BAR.SYNC")) == (key == "F")
        elif key in ("seed", "skip", "C"):
            assert stores == 11 and ops["BAR.SYNC"] == 2*int(fixed)+int(key != "C")
            if not fixed:
                assert ops["SHFL.IDX"] == (7 if key == "seed" else 1)
        else:
            assert not stores and not ops["BAR.SYNC"]
    # Keep the loop header, increment and back edge. Price the grid protocol
    # with its measured barrier tariff instead of charging each poll here.
    common = list(range(header))
    common += epochs*([header, header+1]+list(range(stop, stop+3)))
    common += (epochs-1)*list(range(stop+3, stop+8))
    paths["entry"] = common
    return paths


def metrics(folder):
    listing = (folder/"assembly.txt").read_text()
    functions = instructions(listing, False, kernel_count=listing.count("Function : "))
    timing = controls(folder, functions)
    fixed = folder.name.startswith("v_")
    return pipeline_metrics(functions, timing, fixed, "_ZN4ring8pipeline")


def pipeline_metrics(functions, timing, fixed, prefix):
    """Count the two multiplier paths for one named pipeline in a linked image."""
    rows = {}
    for kernel, code in functions.items():
        if not kernel.startswith(prefix):
            continue
        paths = roles(code, fixed)
        definitions = {"visits": [1]*len(code), "spacing": [s for s, _ in timing[kernel]],
                       "waits": [int(mask != 0) for _, mask in timing[kernel]]}
        for metric, cost in definitions.items():
            sums = {key: sum(cost[i] for i in path) for key, path in paths.items()}
            sums["B"] = (sums.pop("seed")+15*sums.pop("skip"))/16
            if fixed:
                sums["idle0"] = sums["idleC"]
            a = int(kernel.split("ILi")[1][0])
            rows[a, metric] = sums
    assert len(rows) == 6
    return rows


def compare(trial, reference):
    audit(trial, CASES)
    audit(reference, REFERENCE)
    records = {}
    for root, names in ((trial, CASES), (reference, REFERENCE)):
        for name in names:
            arm = name.split("_")[0]
            if arm == "forward":
                continue  # Positive spill control.
            records[name] = metrics(root/name)
    assert records["v_one"] == records["v_four"]
    masks = {tuple(n > 0 for n in row) for row in arrangements()}
    trace = seam.move(seam.work.make_plan(10, True)[0])
    for key, v in records["v_one"].items():
        loads = [fixed_paths(v, mask) for mask in masks]
        ref = fixed_paths(v, PAIRING)
        print(*key, "V", v, "minimum, paired, maximum", min(loads), ref, max(loads))
        for arm in ("direct", "shift"):
            costs = [records[arm+"_"+end][key] for end in ("low", "high")]
            peaks = [retimed(trace, c) for c in costs]
            print(*key, arm, "low/high, minimum saving %",
                  *peaks, round(100*(1-max(peaks)/min(loads)), 7))
            if key == (1, "visits"):
                assert costs[0] == costs[1]
                print(arm, costs[0])
    joint(records, masks, trace)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all path checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("trial", type=Path)
    cli.add_argument("reference", type=Path)
    args = cli.parse_args()
    compare(args.trial, args.reference)
