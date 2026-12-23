"""Replay the two scratch-row permutations against both sm_75 disassemblies."""

from argparse import ArgumentParser
from functools import partial
from pathlib import Path
import re

from gfn_skip_counts import opcode, verified
from gfn_skip_divide8_sass import GROUPS, PER_FIELD, occupancy, trace
from gfn_skip_signal_counts import (
    ACQUIRE, FLAT, MIDDLE, RELEASE, offsets, paths, pcs, release, retry,
)
from gfn_skip_weave import ARMS


SIGNAL = 157_761_960
HELD = 0x210000


def bootstrap(code, scale):
    """Recover each held-plane displacement even when the compiler reuses registers."""
    assert code[154:159] == [
        "LOP3.LUT R4, R4, 0x20, RZ, 0xc0, !PT", "LOP3.LUT R5, R3, 0x10, RZ, 0xc0, !PT",
        "IMAD R4, R4, 0x5, RZ", f"IMAD R5, R5, {scale}, RZ", "LOP3.LUT R4, R4, R5, R3, 0x96, !PT"]
    assert code[146] == "MOV R50, 0x4"
    assert code[163] == "LOP3.LUT R28, R5, 0xffffffe0, R54, 0xe2, !PT"
    # R28 holds a physical offset within a 16,384-word plane. OR therefore
    # adds the selected field. Field zero folds the whole held offset here.
    words = {}
    bases = {}
    fields = []
    for i in range(164, 547):
        row = re.fullmatch(r"LOP3.LUT (R\d+), R28, (0x[\da-f]+), RZ, 0xfc, !PT", code[i])
        address = re.fullmatch(r"IMAD.WIDE.U32 (R\d+), (R\d+), R50, c\[0x0\]\[0x168\]", code[i])
        if row:
            words[row[1]] = int(row[2], 16)
            assert words[row[1]] % 16384 == 0
        if address:
            bases[address[1]] = 4*words[address[2]]
        if opcode(code[i]) == "LDG.E.SYS":
            (base, disp), = offsets(code, [i])
            fields.append(bases[base]+disp)
    assert sorted(fields) == [HELD+65536*j for j in range(11)]


def narrow(code, positions, split, held=False):
    """Each base must cover its complete set of sixteen or eight digit displacements."""
    addrs = offsets(code, positions)
    bases = sorted({reg for reg, _ in addrs})
    assert len(bases) == (2 if split else 1)
    digits = (0, 1, 4, 5, 8, 9, 12, 13) if split else range(16)
    bias = HELD if held else 0
    assert addrs == [(reg, bias+j*4096) for reg in bases for j in digits]
    return tuple(bases)


def wide(code, positions, held=False):
    addrs = offsets(code, positions)
    assert len({reg for reg, _ in addrs}) == 1
    bias = 127*32*4 if held else 0
    assert [v for _, v in addrs] == [bias+j*524288 for j in range(16)]


def ordering(code, combined, starts, *, arm):
    assert not combined
    inverse_single = arm == "inverse"
    scale = "0xa" if inverse_single else "0xe"
    carry, forward, inverse = starts
    boot, first, later, ready, reuse = loads = pcs(code, ACQUIRE)
    carried, held, released, written = stores = pcs(code, RELEASE)
    bars = pcs(code, "BAR.SYNC", 67, written)
    init, pre, gather, h_turn, h_done, f_start, f_turn, i_turn, i_done = bars
    assert code[1:8] == [
        "S2R R61, SR_TID.X", "S2R R0, SR_CTAID.X", "ISETP.GT.AND P0, PT, R61, 0x5f, PT",
        "ISETP.NE.OR P0, PT, R0, RZ, P0", "@!P0 IMAD.MOV.U32 R2, RZ, RZ, 0x4",
        "@!P0 IMAD.WIDE R2, R61, R2, c[0x0][0x168]", "@!P0 STG.E.SYS [R2+0x2c0000], RZ"]
    assert pcs(code, "BAR.SYNC", 0, 67) == [16, 66]
    assert code[26] == "MEMBAR.ALL.GPU" and code[35] == "ERRBAR"
    assert opcode(code[42]) == "ATOM.E.ADD.STRONG.GPU" and opcode(code[50]) == "LD.E.STRONG.GPU"
    assert code[67] == "ISETP.GE.AND P0, PT, R0, 0x2c, PT"
    assert pcs(code, "CCTL.IVALL") == [52]+[i+2 for i in loads]
    assert len(pcs(code, "ERRBAR")) == len(pcs(code, "MEMBAR.ALL.GPU")) == 5
    assert (boot, first, init, carry, later, pre, gather) == (87, 124, 547, 567, 576, 593, 1156)
    assert "0xb0021" in code[80] and "0xb0000" in code[117] and "0xb0000" in code[549]
    assert code[boot+1] == code[first+1] == "ISETP.NE.AND P0, PT, R4, RZ, PT"
    bootstrap(code, scale)

    # Carry computes the remapped row once above the loop. The physical
    # pointer is identical for the eleven reads and eleven writes.
    assert code[558] == "LOP3.LUT R0, R5, 0x40, RZ, 0xc0, !PT"
    assert code[560] == "LOP3.LUT R4, R5, 0x10, RZ, 0xc0, !PT"
    assert code[561] == "SHF.R.U32.HI R0, RZ, 0x1, R0"
    assert code[563:567] == [f"IMAD R4, R4, {scale}, RZ", "IMAD R0, R0, 0x5, RZ",
                            "LOP3.LUT R7, R0, R4, R5, 0x96, !PT", "LEA R4, R7, R2, 0x5"]
    assert code[carry:carry+2] == ["ISETP.NE.AND P0, PT, R6, 0x7f, PT",
                                  "ISETP.EQ.OR P0, PT, R6, RZ, !P0"]
    assert code[later+1] == "ISETP.GT.U32.AND P0, PT, R5, R6, PT"
    inputs = pcs(code, "LDG.E.SYS", carry, gather)
    outputs = pcs(code, "STG.E.SYS", carry, gather)
    assert offsets(code, inputs) == offsets(code, outputs) == [("R20", 65536*j) for j in range(11)]
    parity, = pcs(code, "STG.E.U8.SYS", carry, gather)
    assert later < pre < min(inputs) <= max(inputs) < parity < min(outputs) <= max(outputs) < gather
    assert code[878] == "ISETP.NE.AND P3, PT, R15, RZ, PT" and code[859] == "S2R R15, SR_TID.X"
    assert code[1154] == "IADD3 R9, R6, 0x1, RZ" and code[carried].endswith("], R9")
    release(code, carried, gather, "@!P3", "0x2c0100")

    assert code[1165] == "ISETP.GE.AND P0, PT, R0, 0x16, PT"
    wide(code, pcs(code, "LDG.E.SYS", carried, h_turn), held=True)
    h_bases = narrow(code, pcs(code, "STG.E.SYS", h_turn, h_done), not inverse_single, held=True)
    assert "ISETP.NE.AND P0, PT, R61, RZ, PT" in code[h_turn:h_done]
    # The inverse design schedules integer setup between ERRBAR and the store.
    assert code[h_done+1] == "@!P0 MEMBAR.ALL.GPU"
    error, = pcs(code, "ERRBAR", h_done, held)
    assert h_done+1 < error < held and code[error] == "@!P0 ERRBAR"
    assert code[held].startswith("@!P0 "+RELEASE) and "0x2c0080" in code[held]
    if inverse_single:
        assert code[1746] == "@!P0 IMAD.MOV.U32 R17, RZ, RZ, 0x1" and code[held].endswith("], R17")
        f_tile, i_tile, generation = "R5", "R7", "R37"
    else:
        assert code[1757] == "@!P0 MOV R39, 0x1" and code[held].endswith("], R39")
        f_tile, i_tile, generation = "R4", "R4", "R41"

    assert held < forward < ready < f_start < f_turn < released < inverse < reuse < i_turn < i_done
    assert any("0xb0040" in s for s in code[held:ready])
    assert code[ready+1].startswith("ISETP.GT.U32.AND P0") and code[ready+1].endswith(f"{f_tile}, PT")
    assert f"ISETP.GT.U32.AND P0, PT, {f_tile}, 0x7b, PT" in code[ready:f_turn]
    assert "ISETP.NE.OR P0, PT, R61, RZ, P0" in code[ready:f_turn]
    assert code[released-5] == f"@!P0 IADD3 {generation}, {f_tile}, 0x2, RZ"
    assert code[released].endswith(f"], {generation}")
    assert f"IADD3 {f_tile}, {f_tile}, 0x1, RZ" in code[released:inverse]
    assert sum(s.startswith("@!PT BRA ") for s in code[forward:f_turn]) == 1
    forward_in = [i for i in pcs(code, "LDG.E.SYS", forward, inverse) if "[R8" not in code[i]]
    assert min(forward_in) > f_start and max(forward_in) < f_turn
    f_bases = narrow(code, forward_in, inverse_single)
    release(code, released, f_turn, "@!P0", "0x2c0080")
    wide(code, pcs(code, "STG.E.SYS", released, inverse))

    wide(code, pcs(code, "LDG.E.SYS", inverse, reuse))
    assert f"ISETP.GE.U32.AND P0, PT, {i_tile}, 0x3, PT" in code[inverse:reuse]
    assert "ISETP.NE.AND P1, PT, R61, RZ, PT" in code[inverse:reuse]
    assert "ISETP.NE.OR P0, PT, R61, RZ, !P0" in code[inverse:reuse]
    assert code[reuse-1] == f"IADD3 R13, {i_tile}, -0x1, RZ" and "0x2c0080" in code[reuse]
    assert code[reuse+1] == "ISETP.GE.U32.AND P0, PT, R12, R13, PT"
    assert f"IADD3 {i_tile}, {i_tile}, 0x1, RZ" in code[i_turn:i_done]
    assert code[written].endswith(f"], {i_tile}")
    i_bases = narrow(code, pcs(code, "STG.E.SYS", i_turn, i_done), not inverse_single)
    release(code, written, i_done, "@!P1", "0x2c0000")
    for start, turn, end in ((carried, h_turn, h_done), (forward, f_turn, inverse),
                             (inverse, i_turn, i_done)):
        assert len(pcs(code, "STS", start, turn)) == len(pcs(code, "LDS.U", turn, end)) == 16
    retries = tuple(retry(code, pc, width) for pc, width in zip(loads, (11, 22, 22, 32, 1), strict=True))
    assert retries == (20, 20, 20, 14, 9)
    return (h_bases, f_bases, i_bases), loads, stores, bars, retries


def audit(root):
    for arm in ARMS:
        checks = []
        for point in ("one", "four"):
            folder = root/(arm+"_"+point)
            for name, code in verified(folder).items():
                if "pipeline" in name:
                    assert occupancy(folder, name) == (64, 32768, 2, 32)
                    assert not any(opcode(s).startswith(("LDL", "STL")) for s in code)
                    checks.append(paths(code, False, ordering_check=partial(ordering, arm=arm)))
                elif "6middle" in name:
                    assert MIDDLE == sum(n*PER_FIELD*len(trace(code, "middle", True, key == "S"))
                                         for key, n in GROUPS.items())
        assert len(checks) == 4 and all(entry == checks[0] for entry in checks)
        layout, setup, controls, weighted, total = checks[0]
        assert total == (156_153_352 if arm == "inverse" else 156_908_744)
        attempts = (32, 32, 32*126, 22*128, 22*124)
        retries = sum(n*d for n, d in zip(attempts, layout[-1], strict=True))
        assert sum(attempts) == 9640 and retries == 145896
        roles = tuple(n+blocks*160 for n, blocks in zip(weighted, (32, 22, 22), strict=True))
        assert sum(roles)+MIDDLE == total
        print(arm, "H/F/I bases, acquires, releases, block barriers, retry lengths", *layout)
        print("C/F/I setup", setup, "loop profiles", dict(controls))
        print("C/F/I with common visits", roles, "step", total, "saved", SIGNAL-total)
        print("Uniform extra failures to exhaust savings vs signal, flat",
              (SIGNAL-total)/retries, (FLAT-total)/retries)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all native checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("compiled", type=Path)
    audit(parser.parse_args().compiled)
