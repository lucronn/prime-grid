"""Check alternating-owner sm_75 handoffs, successful warp paths and retry costs."""

from argparse import ArgumentParser
from collections import Counter
from functools import cache
from pathlib import Path

from gfn_skip_counts import opcode, verified
from gfn_skip_divide8_sass import GROUPS, PER_FIELD, occupancy, trace
from gfn_skip_signal_counts import ACQUIRE, FLAT, MIDDLE, RELEASE, offsets, pcs, release, retry
from gfn_skip_slope_counts import target


FIXED = 157_761_960
WAITS = (32, 32, 32*126, 44*64)
DELAY = ["VOTE.ANY", "YIELD", "VOTEU.ANY", "LOP3.LUT", "BRA.U", "BRA"]


def handoffs(code, combined):
    """Verify the actual waits, generation arithmetic and data boundaries."""
    ready = 1790 if combined else 1810
    published = 1823 if combined else 1804
    gather = 1807 if combined else 1793
    forward = 1807 if combined else 1827
    turn = 2137 if combined else 2146
    done = 2405 if combined else 2409
    barriers = [16, 66, 525, 568, 1131, 1477, gather]
    if not combined:
        barriers.append(forward)
    assert pcs(code, "BAR.SYNC", 0, done) == barriers+[turn]
    assert pcs(code, ACQUIRE) == [88, 125, 551, ready]
    assert pcs(code, RELEASE) == [1135, published]
    assert pcs(code, "MEMBAR.ALL.GPU") == [26, 1132, published-2]
    assert pcs(code, "ERRBAR") == [34, 1134, published-1]
    assert pcs(code, "CCTL.IVALL") == [52, 90, 127, 553, ready+2]
    assert code[1:8] == [
        "S2R R61, SR_TID.X", "S2R R5, SR_CTAID.X", "ISETP.GT.AND P0, PT, R61, 0x5f, PT",
        "ISETP.NE.OR P0, PT, R5, RZ, P0", "@!P0 IMAD.MOV.U32 R2, RZ, RZ, 0x4",
        "@!P0 IMAD.WIDE R2, R61, R2, c[0x0][0x168]", "@!P0 STG.E.SYS [R2+0x2c0000], RZ"]
    assert opcode(code[42]) == "ATOM.E.ADD.STRONG.GPU" and opcode(code[50]) == "LD.E.STRONG.GPU"
    assert code[67:70] == ["S2R R0, SR_CTAID.X", "ISETP.GE.AND P0, PT, R0, 0x2c, PT",
                           "@!P0 BRA 0x4740"]
    # Carry warp zero reads the odd held pieces. Warp one takes bank zero.
    assert "0xb0021" in code[81] and "0xb0000" in code[118]
    assert code[89] == code[126] == "ISETP.NE.AND P0, PT, R0, RZ, PT"
    assert code[535:537] == ["ISETP.NE.AND P0, PT, R8, 0x7f, PT",
                             "ISETP.EQ.OR P0, PT, R8, RZ, !P0"]
    gen = "R11" if combined else "R15"
    assert code[539:541] == ["IMAD.SHL.U32 R6, R8, 0x20, RZ", "IADD3 R0, R8, 0x3, RZ"]
    assert code[542:545] == ["LOP3.LUT R6, R6, 0x20, R5, 0xe2, !PT",
                             f"SHF.R.U32.HI {gen}, RZ, 0x1, R0",
                             "LOP3.LUT R6, R6, 0xb0000, RZ, 0xfc, !PT"]
    assert code[552] == f"ISETP.GE.U32.AND P0, PT, R0, {gen}, PT"
    assert "S2R R25, SR_TID.X" in code[568:838] and code[838] == "ISETP.NE.AND P3, PT, R25, RZ, PT"
    assert code[1129] == "IADD3 R7, R8, 0x1, RZ" and code[1135].endswith("], R7")
    release(code, 1135, 1131, "@!P3", "0x2c0100")
    fields = [65536*j for j in range(11)]
    assert [v for _, v in offsets(code, pcs(code, "LDG.E.SYS", 126, 525))] == fields
    inputs = pcs(code, "LDG.E.SYS", 568, 1131)
    outputs = pcs(code, "STG.E.SYS", 568, 1131)
    assert offsets(code, inputs) == offsets(code, outputs)
    assert [v for _, v in offsets(code, inputs)] == fields
    assert max(inputs) < 935 < min(outputs) and pcs(code, "STG.E.U8.SYS") == [935]

    # Inverse and forward each transfer sixteen words and transpose once.
    wide_in = offsets(code, pcs(code, "LDG.E.SYS", 1194, 1477))
    wide_out = offsets(code, pcs(code, "STG.E.SYS", turn, done))
    wide = [524288*j for j in range(16)]
    assert [v for _, v in wide_in] == [v for _, v in wide_out] == wide
    narrow_out = offsets(code, pcs(code, "STG.E.SYS", 1478, 1787))
    assert Counter(v for _, v in narrow_out) == {k*8192: 4 for k in (0, 1, 4, 5)}
    root = "R30" if combined else "R34"
    narrow_in = [(r, v) for r, v in offsets(code, pcs(code, "LDG.E.SYS", forward, turn)) if r != root]
    assert Counter(v for _, v in narrow_in) == {k*4096: 2 for k in (0, 1, 4, 5, 8, 9, 12, 13)}
    for start, barrier, stop in ((1194, 1477, 1787), (forward, turn, done)):
        assert len(pcs(code, "STS", start, barrier)) == len(pcs(code, "LDS.U", barrier, stop)) == 16

    # Nonleader warps skip ten sites via BRA/BSYNC. Warp zero visits the
    # unpredicated store under a one-lane mask.
    assert code[published-2:published] == ["MEMBAR.ALL.GPU", "ERRBAR"]
    assert target(code[published-10]) == published+1 and code[published+1] == "BSYNC B0"
    assert "0xb0040" in code[1180] and "0xb0000" in code[published-7]
    if combined:
        assert code[1153] == "ISETP.GT.AND P1, PT, R7, 0x15, PT"
        assert code[1191:1193] == ["SEL R8, RZ, 0x1, !P1", "IMAD R8, R5, 0x2, -R8"]
        assert code[1787:1789] == ["ISETP.NE.AND P2, PT, R5, RZ, PT",
                                  "ISETP.GT.OR P0, PT, R61, 0x1f, !P2"]
        assert code[1791] == "ISETP.GE.U32.AND P0, PT, R13, R8, PT"
        assert code[1805] == "ISETP.GT.U32.AND P0, PT, R5, 0x3f, PT"
        assert code[1808] == "ISETP.NE.OR P0, PT, R61, RZ, P0"
        assert code[1814:1816] == ["SEL R12, RZ, 0x20, !P1", "IADD3 R5, R5, 0x1, RZ"]
        assert code[published] == RELEASE+" [R12], R5"
    else:
        assert code[1155] == "ISETP.GT.AND P0, PT, R7, 0x15, PT"
        assert code[1191:1193] == ["SEL R10, RZ, 0x1, !P0", "LEA R10, R5, -R10, 0x1"]
        assert code[1787] == "ISETP.GT.U32.AND P1, PT, R5, 0x3f, PT"
        assert code[1791] == "ISETP.NE.AND P1, PT, R61, RZ, PT"
        assert code[1795:1797] == ["SEL R8, RZ, 0x20, !P0", "IADD3 R11, R5, 0x1, RZ"]
        assert code[published] == RELEASE+" [R8], R11"
        assert code[1806] == "ISETP.NE.AND P1, PT, R5, RZ, PT"
        assert code[1808] == "ISETP.GT.AND P1, PT, R61, 0x1f, PT"
        assert code[1811] == "ISETP.GE.U32.AND P1, PT, R9, R10, PT"
    partial = tuple(retry(code, pc, n) for pc, n in ((88, 11), (125, 22), (551, 22)))
    passed = ready+8
    assert [opcode(s) for s in code[ready+3:passed]] == [
        "BRA.DIV", "VOTE.ANY", "VOTEU.ANY", "LOP3.LUT", "ISETP.EQ.U32.AND"]
    assert code[passed].startswith("@P0 BRA " if combined else "@P1 BRA ")
    assert target(code[passed]) == passed+7
    assert [opcode(s) for s in code[passed+1:passed+7]] == DELAY
    assert target(code[passed+5]) == ready and target(code[passed+6]) == passed+1
    return partial+(passed+6-ready,)


def replay(code, combined):
    """Take each converged route once per warp, including disabled predicate sites."""
    retry_lengths = handoffs(code, combined)
    assert code[1133] == "ISETP.GE.U32.AND P0, PT, R7, 0x80, PT" and target(code[1139]) == 535
    assert target(code[1193]) == 1787 and code[1190].endswith("R5, 0x40, PT")
    carry_exit, column_exit = pcs(code, "EXIT")
    assert carry_exit == 1136 and code[carry_exit] == "@P0 EXIT"
    if combined:
        assert code[1812] == "ISETP.GE.U32.AND P3, PT, R32, 0x41, PT"
        assert code[column_exit] == "@P3 EXIT" and target(code[2407]) == 1190
        back = 2407
    else:
        assert code[2408] == "ISETP.GE.U32.AND P1, PT, R5, 0x41, PT"
        assert code[column_exit] == "@P1 EXIT" and target(code[2414]) == 1190
        assert [opcode(s) for s in code[2410:2416]] == DELAY and target(code[2415]) == 2410
        back = 2414

    @cache
    def path(start, stop, decisions=()):
        branches = [i for i in pcs(code, "BRA", start, stop) if code[i].startswith("@")]
        take = dict(zip(branches, decisions, strict=True))
        pc = start
        counts = Counter()
        while pc < stop:
            op = opcode(code[pc])
            counts[op] += 1
            if op == "BRA.CONV" or take.get(pc):
                jump = target(code[pc])
                assert pc < jump <= stop
                pc = jump
            else:
                assert op not in ("CALL.REL.NOINC", "RET.REL.NODEC")
                assert op != "BRA" or pc in take or pc in (1139, back)
                assert op != "BRA.U" or pc == back
                pc += 1
        return counts

    common = path(0, 8)+path(67, 70, (False,))
    assert common.total() == 11
    roles = [Counter(), Counter()]
    profile = Counter()
    for warp, repeat in ((0, 1), (1, 1), (2, 14)):
        other = warp != 0
        setup = path(70, 535, (other, False, True, warp != 1, False, True,
                               other, False, False, False, False))
        assert setup[ACQUIRE] == int(warp < 2) and setup["BAR.SYNC"] == 1
        carry = common+setup
        columns = common+path(1140, 1190)
        for t in range(128):
            stop = carry_exit+1 if t == 127 else 1140
            step = path(535, stop, (t in (0, 127), other, False, True))
            assert step[ACQUIRE] == int(0 < t < 127 and not other)
            assert step[RELEASE] == 1  # Only lane zero passes the store predicate.
            profile["carry", other, step.total()] += repeat
            carry.update(step)
        for i in range(65):
            if combined:
                take = (i == 64, other or i == 0, True, other or i == 64, i == 0)
            else:
                take = (i == 64, i == 64, other, i == 0, other, True, False)
            step = path(1190, column_exit+1 if i == 64 else back+1, take)
            assert step[ACQUIRE] == int(i > 0 and not other)
            assert step[RELEASE] == int(i < 64 and not other)
            profile["column", other, step.total()] += repeat
            columns.update(step)
        assert carry["EXIT"] == 128 and columns["EXIT"] == 65
        for counts, role in zip(roles, (carry, columns), strict=True):
            counts.update({op: n*repeat for op, n in role.items()})
    assert [c[ACQUIRE] for c in roles] == [128, 64]
    assert [c["BAR.SYNC"] for c in roles] == [16*255, 16*(193 if combined else 256)]
    assert [c["YIELD"] for c in roles] == [0, 0 if combined else 16*64]
    weighted = tuple(n*c.total() for c, n in zip(roles, (32, 44), strict=True))
    return weighted, profile, retry_lengths


def audit(root):
    for arm in ("separate", "combined"):
        checks = []
        for point in ("one", "four"):
            folder = root/(arm+"_"+point)
            for name, code in verified(folder).items():
                if "pipeline" in name:
                    assert occupancy(folder, name) == (64, 32768, 2, 32)
                    assert not any(opcode(s).startswith(("LDL", "STL")) for s in code)
                    checks.append(replay(code, arm == "combined"))
                elif "6middle" in name:
                    assert MIDDLE == sum(n*PER_FIELD*len(trace(code, "middle", True, key == "S"))
                                         for key, n in GROUPS.items())
        assert len(checks) == 4 and all(entry == checks[0] for entry in checks)
        weighted, profile, lengths = checks[0]
        total = sum(weighted)+MIDDLE
        retries = sum(n*d for n, d in zip(WAITS, lengths, strict=True))
        assert sum(WAITS) == 6912 and retries == 121344
        assert total == (158_685_152 if arm == "combined" else 158_997_024)
        print(arm, "carry and column visits", weighted, "profiles", dict(profile))
        print("Step", total, "delta vs fixed", total-FIXED, "saved vs flat", FLAT-total)
        print("Retry costs", lengths, retries, "uniform failure crossover vs fixed",
              (total-FIXED)/(145896-retries), "vs flat", (FLAT-total)/retries)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all native checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("compiled", type=Path)
    audit(parser.parse_args().compiled)
