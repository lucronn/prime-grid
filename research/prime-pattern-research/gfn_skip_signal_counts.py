"""Trace successful native handoffs and retry loops for both flat signal kernels."""

from argparse import ArgumentParser
from collections import Counter
from functools import cache
from pathlib import Path
import re

from gfn_skip_counts import instructions, opcode
from gfn_skip_divide8_sass import GROUPS, PER_FIELD, trace
from gfn_skip_slope_counts import target


ACQUIRE = "LDG.E.STRONG.GPU"
RELEASE = "STG.E.STRONG.GPU"
FLAT = 161_537_696
MIDDLE = 66_891_776


def pcs(code, op, start=0, end=None):
    return [i for i in range(start, len(code) if end is None else end) if opcode(code[i]) == op]


def retry(code, load, width):
    """The immediate retry takes BRA.U. Each scheduler delay repeats six sites."""
    assert code[load+2] == "CCTL.IVALL"
    passed = load+{11: 9, 22: 9, 32: 8, 1: 3}[width]
    assert code[passed].startswith("@P0 BRA ") and target(code[passed]) == passed+7
    if width != 1:
        assert [opcode(s) for s in code[passed-5:passed]] == [
            "BRA.DIV", "VOTE.ANY", "VOTEU.ANY", "LOP3.LUT", "ISETP.EQ.U32.AND"]
    if width in (11, 22):
        # Nonparticipating lanes vote true and rejoin at the BSYNC.
        assert code[load-5].endswith(f"{hex(width-1)}, PT")
        assert code[load-2].endswith("PT, PT, PT, PT, 0x80, 0x0")
        assert target(code[load-1]) == load+3 and opcode(code[load+3]) == "BSYNC"
    tail = code[passed+1:passed+7]
    assert [opcode(s) for s in tail] == [
        "VOTE.ANY", "YIELD", "VOTEU.ANY", "LOP3.LUT", "BRA.U", "BRA"]
    assert target(tail[-1]) == passed+1
    start = target(tail[-2])
    assert start == (load-5 if width in (11, 22) else load)
    return passed+6-start


def release(code, store, barrier, guard, offset):
    """Check the same leader predicate on the GPU fence, error barrier and store."""
    assert code[barrier] == "BAR.SYNC 0x0"
    fence, = pcs(code, "MEMBAR.ALL.GPU", barrier, store)
    assert barrier < fence < store-1 and code[fence] == guard+" MEMBAR.ALL.GPU"
    assert code[store-1] == guard+" ERRBAR"
    assert code[store].startswith(guard+" "+RELEASE) and offset in code[store]


def offsets(code, positions):
    out = []
    for i in positions:
        operand = re.search(r"\[(R\d+)(?:\+(0x[\da-f]+))?\]", code[i])
        assert operand and not code[i].startswith("@")
        out.append((operand[1], int(operand[2] or "0", 16)))
    return sorted(out)


def ordering(code, combined, starts):
    """Check the actual load, transpose, data store and publication order."""
    carry, forward, inverse = starts
    boot, first, later, ready, reuse = loads = pcs(code, ACQUIRE)
    carried, held, released, written = stores = pcs(code, RELEASE)
    bars = pcs(code, "BAR.SYNC", 67, written)
    if combined:
        init, gather, h_turn, h_done, f_start, f_turn, i_turn, i_done = bars
    else:
        init, pre, gather, h_turn, h_done, f_start, f_turn, i_turn, i_done = bars
    assert len(pcs(code, "CCTL.IVALL")) == 6
    assert len(pcs(code, "ERRBAR")) == len(pcs(code, "MEMBAR.ALL.GPU")) == 5
    thread = "R4" if combined else "R61"
    assert code[1:8] == [f"S2R {thread}, SR_TID.X", "S2R R0, SR_CTAID.X",
                         f"ISETP.GT.AND P0, PT, {thread}, 0x5f, PT",
                         "ISETP.NE.OR P0, PT, R0, RZ, P0", "@!P0 IMAD.MOV.U32 R2, RZ, RZ, 0x4",
                         f"@!P0 IMAD.WIDE R2, {thread}, R2, c[0x0][0x168]",
                         "@!P0 STG.E.SYS [R2+0x2c0000], RZ"]
    assert pcs(code, "BAR.SYNC", 0, 67) == [16, 66]
    assert "MEMBAR.ALL.GPU" in code[26] and code[35] == "ERRBAR"
    assert opcode(code[42]) == "ATOM.E.ADD.STRONG.GPU"
    assert opcode(code[50]) == "LD.E.STRONG.GPU" and code[52] == "CCTL.IVALL"
    assert code[67] == "ISETP.GE.AND P0, PT, R0, 0x2c, PT"
    assert all(x in "\n".join(code[69:init]) for x in ("0xb0021", "0xb0000", "0x84000"))
    assert "0xb0040" in "\n".join(code[held:ready]) and "0x2c0080" in code[reuse]
    assert all("ISETP.NE.AND" in code[i+1] and code[i+1].endswith("RZ, PT") for i in (boot, first))
    assert "ISETP.GT.U32.AND" in code[ready+1] and code[ready+1].endswith("R6, PT")
    assert code[reuse-1] == "IADD3 R13, R3, -0x1, RZ"
    assert code[reuse+1] == "ISETP.GE.U32.AND P0, PT, R12, R13, PT"
    assert "ISETP.GE.U32.AND P0, PT, R3, 0x3, PT" in code[inverse:reuse]
    assert "ISETP.GT.U32.AND P0, PT, R6, 0x7b, PT" in code[ready:released]
    assert code[released-5] == "@!P0 IADD3 R27, R6, 0x2, RZ"
    assert any(s.endswith("MOV R29, 0x1") for s in code[h_turn:held])
    assert "ISETP.GE.AND P0, PT, R0, 0x16, PT" in code[carried:h_turn]
    assert "IADD3 R3, R3, 0x1, RZ" in code[i_turn:i_done]
    assert "IADD3 R6, R6, 0x1, RZ" in code[released:inverse]
    assert code[written].endswith("], R3") and code[released].endswith("], R27")
    assert code[held].endswith("], R29") and "ISETP.NE.AND P1, PT, R61, RZ, PT" in code[inverse:reuse]
    f_thread = "R55" if combined else "R61"
    assert f"ISETP.NE.OR P0, PT, {f_thread}, RZ, P0" in code[ready:released]
    h_thread = "R30" if combined else "R61"
    assert f"ISETP.NE.AND P0, PT, {h_thread}, RZ, PT" in code[h_turn:held]

    release(code, carried, gather, "@!P0" if combined else "@!P3", "0x2c0100")
    release(code, held, h_done, "@!P0", "0x2c0080")
    release(code, released, f_turn, "@!P0", "0x2c0080")
    release(code, written, i_done, "@!P1", "0x2c0000")
    # Bootstrap reads the held slot. Warp one acquires I0 before the shared barrier.
    source = pcs(code, "LDG.E.SYS", 69, init)
    assert boot < first < min(source) and len(source) == 11
    assert [v for _, v in offsets(code, source)] == [j*65536 for j in range(11)]
    assert init < carry
    inputs = pcs(code, "LDG.E.SYS", carry, gather)
    outputs = pcs(code, "STG.E.SYS", carry, gather)
    assert offsets(code, inputs) == offsets(code, outputs)
    assert [v for _, v in offsets(code, inputs)] == [j*65536 for j in range(11)]
    parity, = pcs(code, "STG.E.U8.SYS", carry, gather)
    assert max(inputs) < parity < min(outputs) and max(outputs) < gather < carried
    if combined:
        assert max(outputs) < later < gather
        assert "ISETP.GT.U32.AND P0, PT, R4, 0x7d, PT" in code[carry:later]
        assert code[later-6] == "IADD3 R8, R4, 0x2, RZ"
        assert code[later+1] == "ISETP.GE.U32.AND P0, PT, R7, R8, PT"
        assert "IADD3 R4, R4, 0x1, RZ" in code[gather:carried] and code[carried].endswith("], R4")
        assert "ISETP.NE.AND P0, PT, R7, RZ, PT" in code[gather:carried]
    else:
        assert later < pre < min(inputs)
        assert code[carry:carry+2] == ["ISETP.NE.AND P0, PT, R6, 0x7f, PT",
                                      "ISETP.EQ.OR P0, PT, R6, RZ, !P0"]
        assert code[later+1] == "ISETP.GT.U32.AND P0, PT, R5, R6, PT"
        assert "IADD3 R9, R6, 0x1, RZ" in code[pre:carried] and code[carried].endswith("], R9")
        assert "ISETP.NE.AND P3, PT, R15, RZ, PT" in code[pre:carried]
    # Held inverse writes all 16 registers before its generation-one release.
    h_out = pcs(code, "STG.E.SYS", h_turn, h_done)
    assert len(h_out) == 16 and all("0x21" in code[i] for i in h_out)
    assert len(pcs(code, "LDG.E.SYS", carried+1, h_turn)) == 16
    assert sum(s.startswith("@!PT BRA ") for s in code[forward:f_turn]) == 1
    assert held < forward < ready < f_start < f_turn < released
    f_in = [i for i in pcs(code, "LDG.E.SYS", forward, inverse) if "[R8" not in code[i]]
    assert min(f_in) > f_start and max(f_in) < f_turn
    assert offsets(code, f_in) == [(r, k*4096) for r in ("R16", "R18")
                                   for k in (0, 1, 4, 5, 8, 9, 12, 13)]
    assert len(pcs(code, "STG.E.SYS", released, inverse)) == 16
    assert len(pcs(code, "LDG.E.SYS", inverse, reuse)) == 16
    i_out = pcs(code, "STG.E.SYS", inverse, written)
    assert len(i_out) == 16 and reuse < i_turn < min(i_out) <= max(i_out) < i_done
    for start, turn, end in ((carried, h_turn, h_done), (forward, f_turn, inverse),
                             (inverse, i_turn, i_done)):
        assert len(pcs(code, "STS", start, turn)) == len(pcs(code, "LDS.U", turn, end)) == 16
    retries = tuple(retry(code, i, n) for i, n in zip(loads, (11, 22, 22, 32, 1), strict=True))
    assert retries == (20, 20, 20, 14, 9)
    return loads, stores, bars, retries


def paths(code, combined, *, ordering_check=ordering):
    """Count visited PCs including predicated-off sites on each converged path."""
    exits = pcs(code, "EXIT")
    backs = [next(i for i in range(stop+1, stop+5) if opcode(code[i]) == "BRA") for stop in exits]
    carry, forward, inverse = starts = tuple(target(code[i]) for i in backs)
    columns = target(code[68])
    split, = pcs(code, "BRA", columns, columns+16)
    assert columns == backs[0]+1 and target(code[split]) == backs[1]+1
    assert [code[i] for i in exits] == ["@P0 EXIT"]*3
    assert all(any(s.endswith(f"{hex(n)}, PT") for s in code[i-64:i] if s.startswith("ISETP.GE.U32"))
               for i, n in zip(exits, (128, 128, 127), strict=True))
    layout = ordering_check(code, combined, starts)
    # Some root layouts emit only BRA.DIV for the forward shuffle fallback.
    fallback = [i for i in pcs(code, "BRA", forward, exits[1]) if code[i].startswith("@!PT ")]
    assert len(fallback) <= 1

    @cache
    def section(start, stop, decisions=()):
        guards = [i for i in pcs(code, "BRA", start, stop) if code[i].startswith("@")]
        take = dict(zip(guards, decisions, strict=True))
        pc = start
        sites = []
        while pc < stop:
            sites.append(pc)
            op = opcode(code[pc])
            if op == "BRA.CONV" or take.get(pc):
                jump = target(code[pc])
                assert pc < jump <= stop
                pc = jump
            else:
                assert op not in ("CALL.REL.NOINC", "RET.REL.NODEC", "BRA.U", "EXIT")
                assert op != "BRA" or pc in take
                pc += 1
        return len(sites), sum(opcode(code[i]) == ACQUIRE for i in sites), sum(
            opcode(code[i]) == "BAR.SYNC" for i in sites)

    # Partial lane branches reach a common BSYNC. Visit each subset's body once.
    def startup(warp):
        other = warp != 0
        return section(69, carry, (other, False, True, warp != 1, False, True,
                                   other, False, False, False, False))

    init = [startup(w) for w in range(3)]
    assert [r[1:] for r in init] == [(1, 1), (1, 1), (0, 1)]
    c_setup = init[0][0]+init[1][0]+14*init[2][0]
    f_setup = 16*section(columns, forward, (False,))[0]
    i_setup = 16*(split+1-columns+section(backs[1]+1, inverse)[0])
    by_role = [c_setup, f_setup, i_setup]
    controls = Counter()
    blocks = Counter()
    for k, (start, stop, back, length) in enumerate(zip(starts, exits, backs, (128, 128, 127), strict=True)):
        for t in range(length):
            for other, count in ((False, 1), (True, 15)):
                if k == 0:
                    if combined:
                        choices = (other or t >= 126, False, True)
                    else:
                        choices = (t in (0, 127), other, False, True)
                elif k == 1:
                    choices = (other, True)+(False,)*len(fallback)
                else:
                    choices = (other or t < 3, True)
                n, polls, bars = section(start, stop, choices)
                visits = n+1+(back-stop if t < length-1 else 0)
                by_role[k] += count*visits
                controls[k, other, visits] += 1
                blocks[k, "poll"] += count*polls
                blocks[k, "bar"] += count*bars
    assert tuple(blocks[k, "poll"] for k in range(3)) == (126, 128, 124)
    assert tuple(blocks[k, "bar"] for k in range(3)) == (16*(128 if combined else 254), 16*256, 16*254)
    weighted = tuple(work*n for work, n in zip(by_role, (32, 22, 22), strict=True))
    # PCs 0..7 clear flags. Omit the one grid.sync body, PCs 8..66.
    total = sum(weighted)+76*16*10+MIDDLE
    return layout, (c_setup, f_setup, i_setup), controls, weighted, total


def audit(root):
    for arm in ("separate", "combined"):
        checks = []
        for point in ("one", "four"):
            folder = root/(arm+"_"+point)
            code_map = instructions((folder/"assembly.txt").read_text(), False)
            log = (folder/"compiler.txt").read_text()
            assert log.count("0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads") == 5
            assert log.count("Used 64 registers, used 1 barriers, 32768 bytes smem") == 4
            for name, code in code_map.items():
                if "pipeline" in name:
                    assert not any(opcode(s).startswith(("LDL", "STL")) for s in code)
                    checks.append(paths(code, arm == "combined"))
                elif "6middle" in name:
                    assert MIDDLE == sum(n*PER_FIELD*len(trace(code, "middle", True, key == "S"))
                                         for key, n in GROUPS.items())
        assert len(checks) == 4 and all(entry == checks[0] for entry in checks)
        layout, setup, controls, weighted, total = checks[0]
        assert total == (157_821_384 if arm == "combined" else 157_761_960)
        attempts = (32, 32, 32*126, 22*128, 22*124)
        retry_sites = sum(n*d for n, d in zip(attempts, layout[-1], strict=True))
        assert sum(attempts) == 9640 and retry_sites == 145896
        print(arm, "acquires, releases, block barriers and retry costs", *layout)
        print("Setup visits per C/F/I block", setup, "loop profiles", dict(controls))
        print("Role totals", weighted, "step", total, "saved %", round(100*(FLAT-total)/FLAT, 7))
        print("Uniform retries before visit advantage disappears", (FLAT-total)/retry_sites)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all native checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("compiled", type=Path)
    audit(parser.parse_args().compiled)
