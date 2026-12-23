"""Check the selected sm_75 handoffs, matched workers and schedule tradeoffs."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from pathlib import Path

from gfn_skip_bank_issue import compare, paired, profile
from gfn_skip_compact import SELECTED, check_files, sources
from gfn_skip_counts import opcode, verified
from gfn_skip_direct_counts import BLOCKS, bootstrap, mix
from gfn_skip_divide8_sass import GROUPS, PER_FIELD, occupancy, trace
from gfn_skip_middle_scout_counts import analyze
from gfn_skip_scale_sass import exits
from gfn_skip_signal_counts import ACQUIRE, RELEASE, offsets, paths, pcs, release, retry
from gfn_skip_weave_counts import narrow, wide


def ordering(code):
    """Track each flag generation and both data ports through the reordered instruction stream."""
    assert code[1:8] == [
        "S2R R0, SR_TID.X", "S2R R3, SR_CTAID.X",
        "ISETP.GT.AND P0, PT, R0, 0x5f, PT", "ISETP.NE.OR P0, PT, R3, RZ, P0",
        "@!P0 MOV R5, 0x4", "@!P0 IMAD.WIDE R4, R0, R5, c[0x0][0x168]",
        "@!P0 STG.E.SYS [R4+0x2c0000], RZ"]
    assert pcs(code, "BAR.SYNC", 0, 2565) == [16, 66, 506, 554, 965, 1231, 1501, 1540, 1791, 2304, 2560]
    assert pcs(code, "MEMBAR.ALL.GPU") == [26, 966, 1502, 1792, 2561]
    assert pcs(code, "ERRBAR") == [36, 967, 1503, 1793, 2563]
    assert opcode(code[42]) == "ATOM.E.ADD.STRONG.GPU" and opcode(code[50]) == "LD.E.STRONG.GPU"
    assert code[67:69] == ["ISETP.GE.AND P0, PT, R3, 0x2c, PT", "@!P0 BRA 0x3ce0"]
    assert code[974] == "ISETP.GE.AND P0, PT, R3, 0x16, PT"
    loads = pcs(code, ACQUIRE)
    assert loads == [87, 124, 537, 1522, 2293]
    assert pcs(code, "CCTL.IVALL") == [52]+[pc+2 for pc in loads]
    assert "0xb0021" in code[80] and "0xb0000" in code[117]
    assert "0xb0000" in code[520] and "0xb0040" in code[1506] and "0x2c0080" in code[2293]
    comparisons = ("ISETP.NE.AND P0, PT, R2, RZ, PT", "ISETP.NE.AND P0, PT, R2, RZ, PT",
                   "ISETP.GT.U32.AND P0, PT, R7, R8, PT", "ISETP.GT.U32.AND P0, PT, R12, R7, PT",
                   "ISETP.GE.U32.AND P0, PT, R8, R9, PT")
    assert tuple(code[i+1] for i in loads) == comparisons
    assert [retry(code, i, n) for i, n in zip(loads, (11, 22, 22, 32, 1), strict=True)] == [20, 20, 20, 14, 9]
    bootstrap(code, 506)
    assert code[528:532] == ["ISETP.NE.AND P0, PT, R8, 0x7f, PT",
                              "ISETP.EQ.OR P0, PT, R8, RZ, !P0", "@P0 BRA 0x22b0", "@P1 BRA 0x2290"]
    reads = pcs(code, "LDG.E.SYS", 554, 965)
    writes = pcs(code, "STG.E.SYS", 554, 965)
    assert offsets(code, reads) == offsets(code, writes) == [("R28", 65536*j) for j in range(11)]
    assert pcs(code, "STG.E.U8.SYS", 554, 965) == [887] and max(reads) < 887 < min(writes)
    assert pcs(code, RELEASE) == [968, 1504, 1794, 2564]
    for pc, bar, guard, offset, generation in (
            (968, 965, "@!P0", "0x2c0100", "R11"), (1504, 1501, "@!P0", "0x2c0080", "R13"),
            (1794, 1791, "@!P0", "0x2c0080", "R17"), (2564, 2560, "@!P1", "0x2c0000", "R39")):
        release(code, pc, bar, guard, offset)
        assert code[pc].endswith("], "+generation)
    assert code[930] == code[1468] == "ISETP.NE.AND P0, PT, R0, RZ, PT"
    assert code[963] == "IADD3 R11, R8, 0x1, RZ" and code[1483] == "@!P0 IMAD.MOV.U32 R13, RZ, RZ, 0x1"
    assert code[1708:1710] == ["ISETP.GT.U32.AND P0, PT, R7, 0x7b, PT", "ISETP.NE.OR P0, PT, R0, RZ, P0"]
    assert code[1790] == "@!P0 IADD3 R17, R7, 0x2, RZ" and code[1972] == "IADD3 R7, R7, 0x1, RZ"
    assert code[2184:2187] == ["ISETP.GE.U32.AND P0, PT, R39, 0x3, PT",
                               "ISETP.NE.OR P0, PT, R0, RZ, !P0", "ISETP.NE.AND P1, PT, R0, RZ, PT"]
    assert code[2292] == "IADD3 R9, R39, -0x1, RZ" and code[2547] == "IADD3 R39, R39, 0x1, RZ"
    # The held-slot bias now occurs in a word index before conversion to bytes.
    assert code[1448] == "IADD3 R27, R12, 0x84000, RZ"
    assert code[1467] == "IMAD.WIDE.U32 R4, R27, R42, c[0x0][0x168]"
    assert code[1541] == "IMAD R13, R13, 0x2c000, R10" and code[2529] == "IMAD R9, R9, 0x2c000, R44"
    wide(code, pcs(code, "LDG.E.SYS", 974, 1231), held=True)
    narrow(code, pcs(code, "STG.E.SYS", 1231, 1501), False)
    narrow(code, pcs(code, "LDG.E.SYS", 1540, 1791), True)
    wide(code, pcs(code, "STG.E.SYS", 1794, 2019))
    wide(code, pcs(code, "LDG.E.SYS", 2053, 2292))
    narrow(code, pcs(code, "STG.E.SYS", 2304, 2560), False)
    assert code[2040] == "IADD3 R36, P0, R8, 0x100, RZ"
    for low, turn, end, base, first in ((974, 1231, 1501, "R38", 270688),
                                        (1540, 1791, 2019, "R38", 262496),
                                        (2053, 2304, 2560, "R48", 266592)):
        assert len(pcs(code, "STS", low, turn)) == len(pcs(code, "LDS.U", turn, end)) == 16
        assert len(pcs(code, "SHFL.BFLY", low, end)) == 8
        roots = pcs(code, "LDG.E.128.SYS", low, end)
        assert offsets(code, roots) == [(base, first+512*i) for i in range(16)]


def audit_selected(folder):
    kernels = verified(folder)
    middle = analyze(folder, kernels)[-1]["visits"]
    assert middle == 61_820_928
    boundary = middle
    for name, code in kernels.items():
        if "7columns" in name:
            occupancy(folder, name)
            phase = "inverse" if "ILb1E" in name else "forward"
            boundary += PER_FIELD*sum(n*len(trace(code, phase, True, g == "S")) for g, n in GROUPS.items())
        if "8pipeline" not in name:
            continue
        assert occupancy(folder, name) == (64, 32768, 2, 32)
        starts, setup, _, weights, _ = paths(code, False, ordering_check=lambda _, __, v: v)
        assert starts == (528, 1520, 2053) and setup == (996, 8736, 688)
        roles = mix(code, starts)
        assert tuple(r.total() for r in roles) == tuple(n+160*b for n, b in zip(weights, BLOCKS, strict=True))
        assert sum(r.total() for r in roles)+middle == 134_402_568
        assert sum(r[ACQUIRE] for r in roles) == 9640
        assert sum(r["BAR.SYNC"] for r in roles) == 16*19_424
        ordering(code)
        for pc in [p+1 for p in pcs(code, ACQUIRE)]+[966, 1502, 1792, 2561, 1448, 1541, 2529]:
            damaged = code.copy()
            damaged[pc] = "NOP"
            try:
                ordering(damaged)
            except AssertionError:
                continue
            raise AssertionError(f"accepted damaged packed path at PC {pc}")
    carry = exits(folder, True)
    assert carry[1] == carry[3] and boundary+carry[1] == 150_309_573
    print(folder.name, "internal, exit, rejected alterations", 134_402_568, boundary+carry[1], 24)


def survey(control, folders):
    """Check the generated sources and compare both multiplier profiles by role."""
    with redirect_stdout(None):
        before = profile(control/"packed_one")[0]
    print("Arm, visits, distance, masks, loads, widths, paired visit savings %")
    scores = {}
    for folder in sorted(folders):
        arm, point = folder.name.split("_")
        assert all((folder/k).read_text() == value for k, value in sources(arm, point).items())
        if arm == "readonly":
            log = (folder/"compiler.txt").read_text()
            assert log.count("64 bytes stack frame, 68 bytes spill stores, 120 bytes spill loads") == 2
            print(folder.name, "rejected for spills")
            continue
        with redirect_stdout(None):
            after = profile(folder)[0]
        if arm in scores:
            assert scores[arm] == after
        scores[arm] = after
        gains = [100*(1-y/x) for x, y in zip(paired(before["visits"]), paired(after["visits"]), strict=True)]
        print(folder.name, *(sum(v) for v in after.values()), round(min(gains), 6), round(max(gains), 6))
    assert min(scores, key=lambda key: sum(scores[key]["visits"])) == SELECTED
    for arm in (SELECTED, "common-wide-negative"):
        print(arm)
        compare(before, scores[arm])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable native checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("packed", type=Path)
    parser.add_argument("combined", type=Path)
    parser.add_argument("additional", type=Path, nargs="*")
    args = parser.parse_args()
    check_files(args.combined)
    survey(args.packed, [p for root in (args.combined, *args.additional) for p in root.iterdir() if p.is_dir()])
