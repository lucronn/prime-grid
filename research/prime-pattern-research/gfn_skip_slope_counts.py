"""Compare native parity carries, including warp reconvergence and placement sensitivity."""

from argparse import ArgumentParser
from collections import Counter
from pathlib import Path

from gfn_direct_sass import path
from gfn_floor_placement import ROLES, assignments
from gfn_skip_counts import CARRIES, COLUMNS, MIDDLE, TILES, opcode, verified
from gfn_skip_placement import Costs, FOLDED, ORIGINAL, SKIPPED, SMS, WARPS, cost_interval, savings
from gfn_skip_slope_native import ARMS, fingerprint, sources


ROW_PINS = {
    "row_one": "52fda26408961fad02bf620237f261eb2b202d78ce339300900461aa5949d157",
    "row_four": "9a8322f4a688119f5c4576b6ea0bac618543d08e2f8fe3e097f7148e12c51d02",
}


def target(line):
    address = int(line.split()[-1], 16)
    assert address % 16 == 0
    return address//16


def convergence(lines, start, end, row):
    """Each full-warp shortcut skips three sites. Verify every fallback and return."""
    tests = [i for i in range(start, end) if opcode(lines[i]) == "BRA.CONV"]
    assert len(tests) == 2
    extra = 0
    for j, i in enumerate(tests):
        assert target(lines[i]) == i+4
        sync = row and j == 1
        call = i+3 if sync else i+2
        assert opcode(lines[call]) == "CALL.REL.NOINC"
        jump = target(lines[call])
        assert jump > end
        register = lines[call-1].split()[1].strip(",")
        assert lines[call-1] == f"MOV {register}, {hex((call+1)*16)}"
        size = 4 if j == 0 else 3
        helper = lines[jump:jump+size]
        assert helper[-1] == f"RET.REL.NODEC {register} 0x0"
        if sync:
            assert opcode(helper[0]) == "WARPSYNC"
            mask = helper[0].split()[1]
            assert lines[i+1] in (f"IMAD.MOV.U32 {mask}, RZ, RZ, -0x1", f"MOV {mask}, 0xffffffff")
        else:
            assert target(lines[call+1]) == i+5 and opcode(lines[call+1]) == "BRA"
            assert helper[-2] == lines[i+4]
            assert opcode(lines[i+4]) == ("SHFL.IDX" if j == 0 else "SHFL.UP")
        extra += size-int(not sync)
    return -6, extra


def column_penalties(lines):
    """Cost of taking the divergent helper for each group of eight column shuffles."""
    penalties = []
    for i, line in enumerate(lines):
        if opcode(line) != "BRA.DIV":
            continue
        first = target(line)
        last = next(j for j in range(first, len(lines)) if opcode(lines[j]) == "BRA")
        join = target(lines[last])
        calls = [target(x) for x in lines[first:last] if opcode(x).startswith("CALL")]
        assert len(calls) == 8 and len(set(calls)) == 1 and i < join < first
        helper = lines[calls[0]:calls[0]+4]
        assert list(map(opcode, helper[1:])) == ["WARPSYNC", "SHFL.BFLY", "RET.REL.NODEC"]
        assert [opcode(x) for x in lines[i+1:join]].count("SHFL.BFLY") == 8
        penalties.append(last+1-first+8*len(helper)-(join-i-1))
    return tuple(penalties)


def analyze(lines, row, middle):
    entry = 89 if row else 87
    assert lines[3].startswith("MOV ") and lines[3].endswith(", RZ")
    assert lines[21].startswith("ISETP.NE.AND") and lines[86].startswith("ISETP.GE.AND")
    assert column_penalties(lines) == (66 if row else 65, 66, 66)
    assert all(opcode(lines[entry+k]) == "BRA" for k in (0, 3, 5))
    dispatch, end, carry = (target(lines[entry+k]) for k in (0, 3, 5))
    if row:
        assert lines[entry-2:entry] == ["BMOV.32.CLEAR RZ, B0", "BSSY B0, "+hex(16*(end+1))]
        assert lines[end] == "BSYNC B0"
    assert lines[end+2+int(row)] == "@P0 EXIT"
    branches = [j for j in range(dispatch, dispatch+32) if opcode(lines[j]) == "BRA"]
    inverse, held, leave = (target(lines[j]) for j in branches)
    forward = branches[-1]+1
    assert leave == end and entry+6 < carry < dispatch < forward < held < inverse < end
    fees = tuple(j-dispatch+1 for j in reversed(branches))
    assert all(lines[j-1] == "BRA "+hex(16*end) for j in (dispatch, held, inverse))
    lengths = []
    for first, last in ((carry, dispatch), (forward, held), (held, inverse), (inverse, end)):
        counts = Counter(map(opcode, lines[first:last]))
        if first == carry:
            assert counts["BAR.SYNC"] == counts["SHFL.UP"] == int(not row)
            assert counts["SHFL.IDX"] == 1 and counts["STG.E.SYS"] == counts["LDG.E.SYS"] == 11
            assert counts["LDG.E.U8.SYS"] == 2 and counts["STG.E.U8.SYS"] == 1
            assert counts["STS"] == counts["LDS.U"] == 12
            assert counts["BRA"] == 3-int(row) and counts["CALL.REL.NOINC"] == 2
        else:
            assert counts["BAR.SYNC"] == counts["BRA.DIV"] == 1
            assert counts["SHFL.BFLY"] == 8 and counts["STG.E.SYS"] == 16
            assert counts["BRA"] == int(last != end) and counts["CALL.REL.NOINC"] == 0
        assert not any(k.startswith(("JMP", "RET", "BRX", "EXIT")) for k in counts)
        lengths.append(counts.total())
    assert sum(lengths) == end-carry-(forward-dispatch)
    return Costs(*lengths, middle, fees), convergence(lines, carry, dispatch, row)


def peak(pairs, cost, overhead, bootstrap, entry=0):
    """Allow the heaviest resident pair to change with the compiler output."""
    fx, hx, ix = cost.dispatch
    f, h, i, c = cost.forward+fx, cost.held+hx, cost.inverse+ix, cost.carry
    phases = ((1, i, h, 0), (1, i, fx, c), (TILES-3, i, f, c), (2, fx, f, c), (1, fx, f, 0))
    overall = cost.middle*MIDDLE
    for epoch, (repeat, inv, fwd, carry) in enumerate(phases):
        fee = overhead+entry*int(epoch == 0)
        work = {"I": WARPS*(inv+fee), "F": WARPS*(fwd+fee),
                "C": WARPS*(carry+fee)+int(bootstrap and epoch == 1)*c}
        overall += SMS*repeat*max(sum(work[r] for r in pair) for pair in pairs)
    return overall


def exposure(supports, costs, charge, entry=0):
    low, high = costs
    return [(peak(p, low, charge, False, entry), peak(p, high, charge, True, entry))
            for p in supports]


def divergent(cost):
    return cost._replace(forward=cost.forward+66, held=cost.held+66, inverse=cost.inverse+66)


def compare(base, revised):
    fixed = [(savings(a, d), savings(b, c))
             for (a, b), (c, d) in zip(base, revised, strict=True)]
    return (min(x for x, _ in fixed), max(y for _, y in fixed),
            savings(min(a for a, _ in base), max(d for _, d in revised)),
            savings(max(b for _, b in base), min(c for c, _ in revised)))


def audit(root):
    supports = sorted({tuple(r for r, n in zip(ROLES, counts, strict=True) if n)
                       for counts in assignments()})
    assert len(supports) == 352
    folded = exposure(supports, (FOLDED, FOLDED), 0)
    original = exposure(supports, (ORIGINAL, ORIGINAL), 0)
    assert folded == [cost_interval(p, FOLDED, True, 0) for p in supports]
    compared = {}
    for arm in ARMS:
        folder = root/arm
        is_row = arm.startswith("row")
        point = arm.split("_")[1]
        data = sources(arm)
        if is_row:
            assert fingerprint(data) == ROW_PINS[arm]
        for name, value in data.items():
            assert (folder/name).read_bytes() == value.encode()
        kernels = verified(folder)
        body, = [v for k, v in kernels.items() if "6middle" in k]
        core, loops, conditional = path(body[:body.index("EXIT")+1])
        assert not loops and not conditional and core.total() == SKIPPED.middle
        for a in (1, 3):
            program, = [v for k, v in kernels.items() if f"8pipelineILi{a}E" in k]
            cost, branch = analyze(program, is_row, core.total())
            wide = SKIPPED._replace(carry=747 if a == 1 else 746-int(point == "four"))
            wide_range = exposure(supports, (wide, wide), 1)
            cases = [cost._replace(carry=cost.carry+delta) for delta in branch]
            overhead = 3*int(is_row)
            revised = exposure(supports, cases, overhead, entry=1)
            core_lo, core_hi = [case.visits()[0] for case in cases]
            charge = (1+overhead*(TILES+2))*(2*COLUMNS+CARRIES)
            print(arm, a, "sites", *cost[:5], cost.dispatch, "core", cost.visits()[0],
                  "with dispatch", cost.visits()[1], "with extra role costs", cost.visits()[1]+charge)
            print("Carry paths", *(case.carry for case in cases), "body bounds", core_lo, core_hi,
                  "saved % vs original", savings(ORIGINAL.visits()[0], core_hi),
                  savings(ORIGINAL.visits()[0], core_lo))
            comparisons = [("wide", wide_range), ("folded", folded), ("original", original)]
            if is_row:
                compact, visits = compared[point, a]
                assert core_hi < visits and max(d for _, d in revised) < max(d for _, d in compact)
                comparisons.append(("compact", compact))
                adverse = [savings(peak(p, divergent(wide), 1, True),
                                   peak(p, divergent(cases[-1]), overhead, True, entry=1))
                           for p in supports]
                print("Divergent column stress vs wide", min(adverse), max(adverse))
            else:
                compared[point, a] = revised, core_lo
            for label, baseline in comparisons:
                print(label, "peak saved % fixed and reassigned", *[round(x, 6) for x in compare(baseline, revised)])
            # First extra instructions per carry warp erasing the worst reassigned folded margin.
            floor = min(x for x, _ in folded)
            low, high = 0, 256
            while low+1 < high:
                penalty = (low+high)//2
                stressed = cases[-1]._replace(carry=cases[-1].carry+penalty)
                if max(peak(p, stressed, overhead, True, entry=1) for p in supports) >= floor:
                    high = penalty
                else:
                    low = penalty
            assert 0 < low < high < 256
            print("First lost folded advantage at extra sites", high)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all native checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    audit(cli.parse_args().root)
