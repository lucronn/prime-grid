"""Reconcile the packed column instructions, including exit costs and release ordering."""

from argparse import ArgumentParser
from pathlib import Path

from gfn_skip_bank import ARMS, sources
from gfn_skip_counts import opcode, verified
from gfn_skip_direct_counts import BLOCKS, Counts, bootstrap, mix, wide_visits
from gfn_skip_divide8_sass import GROUPS, PER_FIELD, occupancy, trace
from gfn_skip_middle_scout_counts import analyze
from gfn_skip_scale_sass import exits
from gfn_skip_signal_counts import ACQUIRE, RELEASE, offsets, paths, pcs, release, retry
from gfn_skip_weave_counts import narrow, wide


def ordering(code, starts):
    """Verify the actual packed handoff sites for both shifts and multipliers."""
    assert starts == (528, 1522, 2070)
    assert code[1:8] == [
        "S2R R0, SR_TID.X", "S2R R2, SR_CTAID.X",
        "ISETP.GT.AND P0, PT, R0, 0x5f, PT", "ISETP.NE.OR P0, PT, R2, RZ, P0",
        "@!P0 MOV R5, 0x4", "@!P0 IMAD.WIDE R4, R0, R5, c[0x0][0x168]",
        "@!P0 STG.E.SYS [R4+0x2c0000], RZ"]
    assert pcs(code, "BAR.SYNC", 0, 2591) == [16, 66, 506, 554, 965, 1230, 1504, 1545, 1809, 2327, 2585]
    assert pcs(code, "MEMBAR.ALL.GPU") == [26, 966, 1505, 1810, 2586]
    assert pcs(code, "ERRBAR") == [36, 967, 1506, 1811, 2588]
    assert opcode(code[42]) == "ATOM.E.ADD.STRONG.GPU" and opcode(code[50]) == "LD.E.STRONG.GPU"
    assert code[67:69] == ["ISETP.GE.AND P0, PT, R2, 0x2c, PT", "@!P0 BRA 0x3ce0"]
    assert code[974] == "ISETP.GE.AND P0, PT, R2, 0x16, PT"
    loads = pcs(code, ACQUIRE)
    assert loads == [87, 124, 537, 1526, 2316]
    assert pcs(code, "CCTL.IVALL") == [52]+[pc+2 for pc in loads]
    assert "0xb0021" in code[80] and "0xb0000" in code[117]
    assert "0xb0000" in code[521] and "0xb0040" in code[1510] and "0x2c0080" in code[2316]
    comparisons = ("ISETP.NE.AND P0, PT, R3, RZ, PT", "ISETP.NE.AND P0, PT, R3, RZ, PT",
                   "ISETP.GT.U32.AND P0, PT, R7, R8, PT", "ISETP.GT.U32.AND P0, PT, R9, R28, PT",
                   "ISETP.GE.U32.AND P0, PT, R12, R13, PT")
    assert tuple(code[i+1] for i in loads) == comparisons
    assert [retry(code, i, n) for i, n in zip(loads, (11, 22, 22, 32, 1), strict=True)] == [20, 20, 20, 14, 9]
    bootstrap(code, 506)
    assert code[528:532] == ["ISETP.NE.AND P0, PT, R8, 0x7f, PT",
                              "ISETP.EQ.OR P0, PT, R8, RZ, !P0", "@P0 BRA 0x22b0", "@P1 BRA 0x2290"]
    reads = pcs(code, "LDG.E.SYS", 554, 965)
    writes = pcs(code, "STG.E.SYS", 554, 965)
    assert offsets(code, reads) == offsets(code, writes) == [("R28", 65536*j) for j in range(11)]
    assert pcs(code, "STG.E.U8.SYS", 554, 965) == [888] and max(reads) < 888 < min(writes)
    assert pcs(code, RELEASE) == [968, 1507, 1812, 2589]
    for pc, bar, guard, offset, generation in (
            (968, 965, "@!P0", "0x2c0100", "R11"), (1507, 1504, "@!P0", "0x2c0080", "R15"),
            (1812, 1809, "@!P0", "0x2c0080", "R39"), (2589, 2585, "@!P1", "0x2c0000", "R6")):
        release(code, pc, bar, guard, offset)
        assert code[pc].endswith("], "+generation)
    assert code[930] == code[1472] == "ISETP.NE.AND P0, PT, R0, RZ, PT"
    assert code[963] == "IADD3 R11, R8, 0x1, RZ" and code[1489] == "@!P0 MOV R15, 0x1"
    assert code[1744:1746] == ["ISETP.GT.U32.AND P0, PT, R28, 0x7b, PT", "ISETP.NE.OR P0, PT, R0, RZ, P0"]
    assert code[1807] == "@!P0 IADD3 R39, R28, 0x2, RZ" and code[2000] == "IADD3 R28, R28, 0x1, RZ"
    assert code[2192:2195] == ["ISETP.GE.U32.AND P0, PT, R6, 0x3, PT",
                               "ISETP.NE.OR P0, PT, R0, RZ, !P0", "ISETP.NE.AND P1, PT, R0, RZ, PT"]
    assert code[2315] == "IADD3 R13, R6, -0x1, RZ" and code[2568] == "IADD3 R6, R6, 0x1, RZ"
    wide(code, pcs(code, "LDG.E.SYS", 974, 1230), held=True)
    narrow(code, pcs(code, "STG.E.SYS", 1230, 1504), False, held=True)
    narrow(code, pcs(code, "LDG.E.SYS", 1545, 1809), True)
    wide(code, pcs(code, "STG.E.SYS", 1812, 2040))
    wide(code, pcs(code, "LDG.E.SYS", 2070, 2314))
    narrow(code, pcs(code, "STG.E.SYS", 2327, 2585), False)
    # Regular I folds 256 entries of 16 bytes each into its base register.
    assert code[2059] == "IADD3 R5, P0, R12, 0x100, RZ" and code[2078] == "LEA R50, P1, R5, R12, 0x4"
    for low, turn, end, base, first in ((974, 1230, 1504, "R46", 270688),
                                        (1545, 1809, 2040, "R46", 262496),
                                        (2070, 2327, 2585, "R50", 266592)):
        assert len(pcs(code, "STS", low, turn)) == len(pcs(code, "LDS.U", turn, end)) == 16
        assert len(pcs(code, "SHFL.BFLY", low, end)) == 8
        roots = pcs(code, "LDG.E.128.SYS", low, end)
        assert offsets(code, roots) == [(base, first+512*i) for i in range(16)]


def negatives(code, starts):
    for pc in [i+1 for i in pcs(code, ACQUIRE)]+[966, 1505, 1810, 2586]:
        damaged = code.copy()
        damaged[pc] = "NOP"
        try:
            ordering(damaged, starts)
        except AssertionError:
            continue
        raise AssertionError(f"accepted missing predicate or fence at {pc}")


def audit(folder):
    arm, point = folder.name.split("_")
    data = sources(arm, point)
    assert all((folder/k).read_text() == value for k, value in data.items())
    kernels = verified(folder)
    usage, _, _, middle = analyze(folder, kernels)
    assert usage[1:] == (3, 0, 0, 0, 0)
    totals = []
    for name, code in kernels.items():
        if "8pipeline" not in name:
            continue
        assert occupancy(folder, name) == (64, 32768, 2, 32)
        starts, setup, _, weighted, _ = paths(code, False, ordering_check=lambda _, __, values: values)
        roles = mix(code, starts)
        visits = tuple(row.total() for row in roles)
        assert visits == tuple(n+160*b for n, b in zip(weighted, BLOCKS, strict=True))
        assert sum(row[ACQUIRE] for row in roles) == 9640
        assert sum(row["BAR.SYNC"] for row in roles) == 16*19424
        if arm == "packed":
            assert setup == (996, 8768, 608)
            ordering(code, starts)
            negatives(code, starts)
        totals.append(Counts((*visits, middle["visits"]), (*map(wide_visits, roles), middle["IMAD.WIDE"])))
    assert len(totals) == 2 and totals[0] == totals[1]
    boundary = middle["visits"]
    for key, code in kernels.items():
        if "7columns" in key:
            occupancy(folder, key)
            phase = "inverse" if "ILb1E" in key else "forward"
            boundary += PER_FIELD*sum(n*len(trace(code, phase, True, g == "S")) for g, n in GROUPS.items())
    last = exits(folder, True)
    assert last[1] == last[3]
    boundary += last[1]
    result = totals[0]
    print(folder.name, result.visits, sum(result.visits), sum(result.wide), "exit", boundary)
    return result, boundary


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable native checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    root = cli.parse_args().root
    results = {arm: audit(root/(arm+"_one")) for arm in ARMS}
    assert min(results, key=lambda arm: sum(results[arm][0].visits)) == "packed"
    assert audit(root/"packed_four") == results["packed"]
