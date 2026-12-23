"""Reconcile sm_75 pipeline controls and price direct wide multiply-adds."""

from argparse import ArgumentParser
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
import re

from gfn_skip_counts import opcode, verified
from gfn_skip_direct import SELECTED, sources
from gfn_skip_divide8_sass import occupancy
from gfn_skip_middle_scout_counts import analyze
from gfn_skip_relay_critical import supports
from gfn_skip_signal_counts import ACQUIRE, MIDDLE, RELEASE, offsets, paths, pcs, release, retry
from gfn_skip_slope_counts import target
from gfn_skip_weave_counts import HELD, narrow, wide


BLOCKS = (32, 22, 22)
BASELINE = 156_153_352


def mix(code, starts, *, by_pc=False):
    """Reconstruct warp multiplicities, optionally keeping every schedule site separate."""
    carry, forward, inverse = starts
    ends = pcs(code, "EXIT")
    columns = target(code[68])
    split, = pcs(code, "BRA", columns, columns+16)
    inverse_setup = target(code[split])
    ops = list(map(opcode, code))

    def charge(start, stop, copies, taken=()):
        pc = start
        while pc < stop:
            counts[pc if by_pc else ops[pc]] += copies
            if pc in taken or ops[pc] == "BRA.CONV":
                jump = target(code[pc])
                assert pc < jump <= stop
                pc = jump
            else:
                pc += 1

    def guards(start, stop):
        return [p for p in pcs(code, "BRA", start, stop) if code[p].startswith("@")]

    result = []
    for role, blocks in enumerate(BLOCKS):
        counts = Counter()
        charge(0, 8, 16)
        charge(67, 69, 16)
        start, stop = starts[role], ends[role]+1
        back = next(i for i in range(stop, stop+4) if ops[i] == "BRA")
        assert target(code[back]) == start
        # Exits all execute, only the final tile skips the back edge.
        charge(stop, back+1, 16*(126 if role == 2 else 127))
        if role == 0:
            boot, _, boot_ok, first, _, first_ok, skip, *_ = guards(69, carry)
            charge(69, carry, 1, (boot_ok, first))
            charge(69, carry, 1, (boot, first_ok, skip))
            charge(69, carry, 14, (boot, first, skip))
            edge, other, _, passed = guards(start, stop)
            charge(start, stop, 2*16, (edge,))
            charge(start, stop, 126, (passed,))
            charge(start, stop, 126*15, (other,))
        elif role == 1:
            charge(columns, forward, 16)
            other, passed, *helpers = guards(start, stop)
            assert len(helpers) <= 1 and all(code[i].startswith("@!PT BRA ") for i in helpers)
            charge(start, stop, 128, (passed,))
            charge(start, stop, 128*15, (other,))
        else:
            charge(columns, split+1, 16)
            charge(inverse_setup, inverse, 16)
            skip, passed = guards(start, stop)
            charge(start, stop, 124, (passed,))
            charge(start, stop, 127*15+3, (skip,))
        result.append(Counter({op: n*blocks for op, n in counts.items()}))
    return result


def wide_visits(counts):
    return sum(n for op, n in counts.items() if op.startswith("IMAD.WIDE"))


def bootstrap(code, stop):
    """Recover held-field offsets before and after register reuse."""
    rows, words, bases, reads = set(), {}, {}, []
    for pc in range(142, stop):
        s = code[pc]
        row = re.fullmatch(r"LOP3.LUT (R\d+), R\d+, 0xffffffe0, R\d+, 0xe2, !PT", s)
        if row:
            rows.add(row[1])
        field = re.fullmatch(r"LOP3.LUT (R\d+), (R\d+), (0x[\da-f]+), RZ, 0xfc, !PT", s)
        if field and field[2] in rows:
            words[field[1]] = int(field[3], 16)
        address = re.fullmatch(r"IMAD.WIDE.U32 (R\d+), (R\d+), (R\d+), c\[0x0\]\[0x168\]", s)
        if address:
            assert any(line in (f"MOV {address[3]}, 0x4", f"IMAD.MOV.U32 {address[3]}, RZ, RZ, 0x4")
                       for line in code[142:pc])
            bases[address[1]] = 4*words[address[2]]
        if opcode(s) == "LDG.E.SYS":
            (base, disp), = offsets(code, [pc])
            reads.append(bases[base]+disp)
    assert sorted(reads) == [HELD+65536*j for j in range(11)]


def ordering(code, combined, starts):
    """Check the actual generation and barrier at every handoff."""
    assert not combined
    carry, forward, inverse = starts
    boot, first, later, ready, reuse = loads = pcs(code, ACQUIRE)
    carried, held, released, written = stores = pcs(code, RELEASE)
    bars = pcs(code, "BAR.SYNC", 67, written)
    init, pre, gather, h_turn, h_done, f_start, f_turn, i_turn, i_done = bars
    thread = code[1].split()[1].rstrip(",")
    assert code[1:5] == [f"S2R {thread}, SR_TID.X", "S2R R0, SR_CTAID.X",
                         f"ISETP.GT.AND P0, PT, {thread}, 0x5f, PT", "ISETP.NE.OR P0, PT, R0, RZ, P0"]
    four = code[5].split()[2].rstrip(",")
    assert code[5] in (f"@!P0 MOV {four}, 0x4", f"@!P0 IMAD.MOV.U32 {four}, RZ, RZ, 0x4")
    assert code[6] == f"@!P0 IMAD.WIDE R2, {thread}, {four}, c[0x0][0x168]"
    assert code[7] == "@!P0 STG.E.SYS [R2+0x2c0000], RZ"
    assert pcs(code, "BAR.SYNC", 0, 67) == [16, 66]
    assert code[26] == "MEMBAR.ALL.GPU" and pcs(code, "ERRBAR", 27, 42) in ([35], [37])
    assert opcode(code[42]) == "ATOM.E.ADD.STRONG.GPU" and opcode(code[50]) == "LD.E.STRONG.GPU"
    assert code[67] == "ISETP.GE.AND P0, PT, R0, 0x2c, PT"
    assert code[68].startswith("@!P0 BRA ") and code[target(code[68])] == "ISETP.GE.AND P0, PT, R0, 0x16, PT"
    assert pcs(code, "CCTL.IVALL") == [52]+[i+2 for i in loads]
    assert len(pcs(code, "ERRBAR")) == len(pcs(code, "MEMBAR.ALL.GPU")) == 5
    assert (boot, first) in ((87, 124), (88, 126))
    assert "0xb0021" in code[boot-7] and "0xb0000" in code[first-7]
    assert "0xb0000" in "\n".join(code[init:carry])
    for pc in (boot, first):
        val = code[pc].split()[1].rstrip(",")
        assert code[pc+1] == f"ISETP.NE.AND P0, PT, {val}, RZ, PT"
    bootstrap(code, init)

    tile = code[carry].split()[3].rstrip(",")
    assert code[carry:carry+2] == [f"ISETP.NE.AND P0, PT, {tile}, 0x7f, PT",
                                  f"ISETP.EQ.OR P0, PT, {tile}, RZ, !P0"]
    assert target(code[carry+2]) == pre+1 and target(code[carry+3]) == pre-1
    val = code[later].split()[1].rstrip(",")
    assert code[later+1] == f"ISETP.GT.U32.AND P0, PT, {val}, {tile}, PT"
    inputs = pcs(code, "LDG.E.SYS", carry, gather)
    outputs = pcs(code, "STG.E.SYS", carry, gather)
    fields = offsets(code, inputs)
    assert fields == offsets(code, outputs) == [(fields[0][0], 65536*j) for j in range(11)]
    parity, = pcs(code, "STG.E.U8.SYS", carry, gather)
    assert first < init < carry < later < pre < min(inputs) <= max(inputs) < parity < min(outputs)
    assert max(outputs) < gather < carried
    guard, generation = code[carried].split()[0], code[carried].split()[-1]
    assert re.fullmatch(r"@!P\d", guard)

    def tids(low, high):
        return [thread]+[s.split()[1].rstrip(",") for s in code[low:high] if s.endswith(", SR_TID.X")]

    assert any(f"ISETP.NE.AND {guard[2:]}, PT, {tid}, RZ, PT" in code[pre:gather]
               for tid in tids(pre, gather))
    assert f"IADD3 {generation}, {tile}, 0x1, RZ" in code[pre:carried]
    release(code, carried, gather, guard, "0x2c0100")

    wide(code, pcs(code, "LDG.E.SYS", carried, h_turn), held=True)
    narrow(code, pcs(code, "STG.E.SYS", h_turn, h_done), False, held=True)
    assert any(f"ISETP.NE.AND P0, PT, {tid}, RZ, PT" in code[h_turn:h_done]
               for tid in tids(carried, h_done))
    assert code[h_done+1] == "@!P0 MEMBAR.ALL.GPU"
    error, = pcs(code, "ERRBAR", h_done, held)
    assert h_done+1 < error < held and code[error] == "@!P0 ERRBAR"
    assert code[held] == "@!P0 STG.E.STRONG.GPU [R6+0x2c0080], R17"
    assert any(s in ("@!P0 MOV R17, 0x1", "@!P0 IMAD.MOV.U32 R17, RZ, RZ, 0x1")
               for s in code[h_turn:held])

    assert held < forward < ready < f_start < f_turn < released < inverse < reuse < i_turn < i_done
    assert any("0xb0040" in s for s in code[held:ready])
    assert code[ready+1] == "ISETP.GT.U32.AND P0, PT, R6, R5, PT"
    assert "ISETP.GT.U32.AND P0, PT, R5, 0x7b, PT" in code[ready:f_turn]
    assert any(f"ISETP.NE.OR P0, PT, {tid}, RZ, P0" in code[ready:f_turn]
               for tid in tids(forward, f_turn))
    assert code[released-5] == "@!P0 IADD3 R37, R5, 0x2, RZ" and code[released].endswith("], R37")
    assert "IADD3 R5, R5, 0x1, RZ" in code[released:inverse]
    forward_in = [p for p in pcs(code, "LDG.E.SYS", forward, inverse) if "[R8" not in code[p]]
    assert min(forward_in) > f_start and max(forward_in) < f_turn
    narrow(code, forward_in, True)
    release(code, released, f_turn, "@!P0", "0x2c0080")
    wide(code, pcs(code, "STG.E.SYS", released, inverse))

    wide(code, pcs(code, "LDG.E.SYS", inverse, reuse))
    assert "ISETP.GE.U32.AND P0, PT, R7, 0x3, PT" in code[inverse:reuse]
    assert any(f"ISETP.NE.AND P1, PT, {tid}, RZ, PT" in code[inverse:reuse]
               and f"ISETP.NE.OR P0, PT, {tid}, RZ, !P0" in code[inverse:reuse]
               for tid in tids(inverse, reuse))
    assert code[reuse-1] == "IADD3 R13, R7, -0x1, RZ" and "0x2c0080" in code[reuse]
    assert code[reuse+1] == "ISETP.GE.U32.AND P0, PT, R12, R13, PT"
    assert "IADD3 R7, R7, 0x1, RZ" in code[i_turn:i_done] and code[written].endswith("], R7")
    narrow(code, pcs(code, "STG.E.SYS", i_turn, i_done), False)
    release(code, written, i_done, "@!P1", "0x2c0000")
    for start, turn, end in ((carried, h_turn, h_done), (forward, f_turn, inverse),
                             (inverse, i_turn, i_done)):
        assert len(pcs(code, "STS", start, turn)) == len(pcs(code, "LDS.U", turn, end)) == 16
    retries = tuple(retry(code, pc, width) for pc, width in zip(loads, (11, 22, 22, 32, 1), strict=True))
    assert retries == (20, 20, 20, 14, 9)
    return starts, loads, stores, bars, retries


def mutations(code, layout):
    """Reject a lost comparison at each acquire and a lost fence at each release."""
    starts, loads, stores, _, _ = layout
    for pc in [i+1 for i in loads]+[max(pcs(code, "MEMBAR.ALL.GPU", 0, i)) for i in stores]:
        damaged = code.copy()
        damaged[pc] = "NOP"
        try:
            ordering(damaged, False, starts)
        except AssertionError:
            continue
        raise AssertionError(f"accepted missing ordering site at {pc}")


@dataclass(frozen=True)
class Counts:
    visits: tuple
    wide: tuple

    def paired(self, price):
        by_role = {}
        for j, role in enumerate("CFI"):
            amount = self.visits[j]+(price-1)*self.wide[j]
            assert amount % BLOCKS[j] == 0
            by_role[role] = amount//BLOCKS[j]
        middle = self.visits[3]+(price-1)*self.wide[3]
        return [middle+40*max(sum(by_role[r] for r in pair) for pair in shape)
                for shape in supports()]


def audit(folder, detailed):
    kernels = verified(folder)
    usage, _, _, middle = analyze(folder, kernels)
    assert usage[1:] == (3, 0, 0, 0, 0)
    result = []
    for mult in (1, 3):
        name, = [key for key in kernels if f"8pipelineILi{mult}E" in key]
        code = kernels[name]
        assert occupancy(folder, name) == (64, 32768, 2, 32)
        assert not any(opcode(s).startswith(("LDL", "STL")) for s in code)
        layout, setup, controls, weighted, old = paths(code, False, ordering_check=ordering)
        roles = mix(code, layout[0])
        visits = tuple(row.total() for row in roles)
        assert visits == tuple(n+160*b for n, b in zip(weighted, BLOCKS, strict=True))
        assert sum(visits) == old-MIDDLE
        assert sum(row[ACQUIRE] for row in roles) == 9640
        assert sum(row["BAR.SYNC"] for row in roles) == 16*19_424
        attempts = (32, 32, 32*126, 22*128, 22*124)
        assert sum(n*d for n, d in zip(attempts, layout[-1], strict=True)) == 145_896
        row = Counts((*visits, middle["visits"]), (*map(wide_visits, roles), middle["IMAD.WIDE"]))
        result.append(row)
        if detailed:
            mutations(code, layout)
            steady = [next(n for (role, other, n), tiles in controls.items()
                           if role == j and other == warp and tiles >= 123)
                      for j in range(3) for warp in (False, True)]
            print("Multiplier", mult, "layout", layout, "setup", setup, "steady", steady)
            print("C/F/I IMAD.WIDE signed, unsigned", [(r["IMAD.WIDE"], r["IMAD.WIDE.U32"]) for r in roles])
        if mult == 1 or row != result[0]:
            print(folder.name, mult, "C/F/I/M visits", row.visits, sum(row.visits),
                  "wide", row.wide, sum(row.wide))
    return tuple(result)


def sensitivity(before, after):
    delta = sum(before.visits)-sum(after.visits)
    extra = sum(after.wide)-sum(before.wide)
    assert delta > 0 and extra > 0
    print("Saved visits, extra wide, break-even relative wide price", delta, extra, 1+delta/extra)
    for j, role in enumerate("CFIM"):
        base = before.visits[j]-after.visits[j]
        change = after.wide[j]-before.wide[j]
        print("Role, saved visits at wide price 1, 2, 4 and 6", role,
              *(base-(p-1)*change for p in (1, 2, 4, 6)))
    for price in range(1, 9):
        old, new = before.paired(price), after.paired(price)
        changes = [100*(a-b)/a for a, b in zip(old, new, strict=True)]
        if price == 1:
            assert min(changes) >= 0
        print("Wide price, aggregate saving, min/max paired %, losses", price,
              delta-(price-1)*extra, round(min(changes), 6), round(max(changes), 6),
              sum(v < 0 for v in changes))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable instruction and counter checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("folders", type=Path, nargs="*")
    parser.add_argument("--selected", type=Path, nargs=2, metavar=("ONE", "FOUR"))
    args = parser.parse_args()
    prior, second = audit(args.baseline, False)
    assert prior == second and sum(prior.visits) == BASELINE
    for candidate in args.folders:
        audit(candidate, False)
    if args.selected:
        for folder, point in zip(args.selected, ("one", "four"), strict=True):
            expected = sources(SELECTED, point)
            assert all((folder/key).read_bytes() == text.encode() for key, text in expected.items())
        outcomes = [row for folder in args.selected for row in audit(folder, True)]
        assert all(row == outcomes[0] for row in outcomes)
        assert sum(outcomes[0].visits) == 143_396_040
        sensitivity(prior, outcomes[0])
