"""Reconcile V and raw regular global loads by lane, warp instruction and address."""

from argparse import ArgumentParser
from collections import Counter
from pathlib import Path

import gfn_ring_indices as ring
import gfn_skip_held_replay as replay
import gfn_skip_wings_interval as interval
from gfn_skip_counts import CARRIES, COLUMNS, MIDDLE, TILES, opcode
from gfn_skip_divide8_sass import GROUPS, PER_FIELD, trace
from gfn_skip_root_stalls import LOAD_BYTES, walk
from gfn_skip_slope_counts import target
from gfn_skip_wings_address import global_access


MIB = 1 << 20
DEEP = 1 << 17
ROOT_ROWS = 2+32+512+8192
SHORT_INVERSE = 3*ROOT_ROWS+10
WINGS = 8*(DEEP+SHORT_INVERSE-14*ROOT_ROWS-104)
TWINS = WINGS+16*(20+16+16)


def native_loads(text, raw):
    """Check both multipliers against the same dynamic read widths per role."""
    names, entry = (interval.WINGS, 94) if raw else (interval.ORIGINAL, 85)
    widths = {}

    def record(role, lines):
        reads = [line for line in lines if opcode(line).startswith("LDG")]
        predicated = [opcode(line) for line in reads if line.startswith("@")]
        assert predicated == (["LDG.E.U8.SYS"]*2 if raw and role == "carry" else [])
        counts = Counter(LOAD_BYTES[opcode(line)] for line in reads)
        assert widths.setdefault(role, counts) == counts

    for name, code in interval.group(text, names[:2]).items():
        if "pipeline" in name:
            dispatch, end, carry = (target(code[entry+i]) for i in (0, 3, 5))
            branches = [i for i in range(dispatch, dispatch+24) if opcode(code[i]) == "BRA"]
            inverse, held, leave = (target(code[i]) for i in branches)
            assert leave == end
            starts = dict(carry=carry, forward=branches[-1]+1, held=held, inverse=inverse)
            for role, start in starts.items():
                lines = [code[i] for i in walk(code, start, end, False)]
                record(role, lines)
                if role == "carry":
                    assert sum(opcode(line) == "STG.E.U8.SYS" for line in lines) == int(raw)
        elif "6middle" in name:
            if raw:
                assert all(code[i].endswith("[R58+0x4]") for i in (326, 555, 1044, 1264))
                assert code[905] == "LDG.E.64.SYS R16, [R16+0x2b3380]"
                for group in GROUPS:
                    pcs = trace(code, "middle", True, group == "S")
                    record(group, [code[i] for i in pcs])
            else:
                lines = code[:code.index("EXIT")+1]
                ops, spans, _ = interval.path(lines)
                assert len(spans) == 4
                for group in GROUPS:
                    record(group, lines)
                    # Loop expansion must add no global reads.
                    assert widths[group] == Counter({LOAD_BYTES[k]: n for k, n in ops.items()
                                                     if k.startswith("LDG")})
    return widths


def roots(raw, base, inverse, i):
    """Yield byte offset and instruction width for one lane in a four-layer run."""
    if not raw:
        for level in range(4):
            count = 1 << level
            for group in range(count):
                mirror = level >= 2 and (group % 2 == 0 if inverse else bool(group & 2))
                offset = (count-1+group)*base+i
                if inverse and level < 2:
                    start = DEEP+(base-2)//5+(10 if base > 2 else 0)
                else:
                    start = base
                    if mirror:
                        offset = (2*count-1-group)*base-1-i
                yield 8*(start+offset), 8
        return

    prior = (base-2)//15
    yield 8*(2+2*prior+inverse*base+i), 8
    twin = TWINS+16*(7*prior+inverse*base)
    yield twin+16*i, 16
    if base == 2 and inverse:
        for plane in (0, 2):
            yield WINGS+16*(plane+i), 16
    else:
        for j in (i, base-1-i):
            yield twin+16*(2*base+j), 16
    if base == 2:
        first = 12 if inverse else 4
        for pair in range(4):
            yield WINGS+16*(first+2*pair+i), 16
    else:
        common = TWINS+16*(7*prior+6*base)
        for j in (i, base-1-i):
            yield twin+16*(4*base+j), 16
            yield common+16*j, 16


def short_reads(raw, role, row, lane):
    """All small-root and modulus loads. lane indexes a 16-thread half-warp."""
    middle = role == "middle"
    forward = role == "forward"
    if raw:
        yield 0, 4 if forward else 8
        reloads = {"middle": 4, "forward": 2, "inverse": 1}
        for _ in range(reloads[role]):
            yield 4, 4
    else:
        yield 0, 4
        if not middle:
            yield 8, 8
    if middle:
        for inverse in (False, True):
            yield from roots(raw, 512, inverse, row)
            yield from roots(raw, 8192, inverse, 16*row+lane)
    else:
        yield from roots(raw, 2, not forward, lane % 2)
        yield from roots(raw, 32, not forward, lane)


def short_sectors(raw, widths):
    """Simulate the two half-warp addresses and four explicit scopes of reuse."""
    totals = Counter()
    field = set()
    for role in ("forward", "inverse", "middle"):
        middle = role == "middle"
        repeat = ring.FIELDS if middle else 2*TILES*ring.FIELDS
        for row in range(512 if middle else 1):
            block = set()
            for warp in range(8 if middle else 16):
                left = list(short_reads(raw, role, row, 2*warp))
                right = short_reads(raw, role, row, 2*warp+1)
                seen = set()
                for (a, size), (b, other) in zip(left, right, strict=True):
                    assert size == other and a % size == b % size == 0
                    assert a//32 == b//32 and min(a, b) >= 0
                    assert max(a, b)+size <= 0x133380
                    seen.add(a//32)
                if not row and not warp:
                    short = Counter(size for _, size in left)
                    if middle:
                        assert widths["T"] == short+Counter({4: 16+3})
                        assert widths["S"] == widths["T"]+Counter({8: int(raw)})
                    else:
                        assert widths[role] == short+Counter({4: 16})
                totals[role] += repeat*len(left)
                totals["warp"] += repeat*len(seen)
                block.update(seen)
            totals["block"] += repeat*len(block)
            field.update(block)
    # Independently count full planes, then the small base-two tables and padding.
    larger = ROOT_ROWS-2
    if raw:
        singles = (2+2*ROOT_ROWS+3)//4
        expected = singles+7*larger//2+3+10
    else:
        expected = 15*larger//4+8+2
    assert len(field) == expected
    totals["field"] = len(field)*ring.FIELDS
    assert widths["held"] == widths["inverse"]
    return totals


def streaming():
    """Factor out pitches and other aligned offsets. Count sectors per warp load."""
    ring.columns()
    global_access(ring.PITCH, 0)
    global_access(ring.WIDTH, 2)
    for warp in range(8):
        lanes = range(32*warp, 32*(warp+1))
        outer = [(i & 215) | ((i & 8) << 2) | ((i & 32) >> 2) for i in lanes]
        assert len({i//8 for i in outer}) == 4
        for size in (2, 4, 8):
            assert len({size*i//32 for i in lanes}) == size
    # Two consecutive tiles fill complementary halves of each parity sector.
    for tile in range(2):
        lanes = range(32*tile, 32*(tile+1), 2)
        for half in (0, ring.SIZE//2):
            assert {((i//2)+half)//32 for i in lanes} == {half//32}
    return 16*4*(2*COLUMNS*TILES+MIDDLE)+(11*4+2)*CARRIES*TILES+3*4*MIDDLE


def profile(raw, widths, common):
    assert widths["carry"] == Counter({4: 11, 2: 1, 1: 2*raw})
    warps = dict(carry=CARRIES*TILES, forward=COLUMNS*TILES, held=COLUMNS,
                 inverse=COLUMNS*(TILES-1), S=GROUPS["S"]*PER_FIELD, T=GROUPS["T"]*PER_FIELD)
    assert widths.keys() == warps.keys()
    logical = sum(warps[role]*size*n*32 for role, reads in widths.items() for size, n in reads.items())
    assert logical == (1768.5 if raw else 1731)*MIB
    roots_by_scope = short_sectors(raw, widths)
    roots_by_scope["instruction"] = sum(roots_by_scope[k] for k in ("forward", "inverse", "middle"))
    parity = 2*CARRIES*TILES*raw
    correction = GROUPS["S"]*PER_FIELD*8*raw
    result = {}
    print("raw" if raw else "V", "MiB logical", logical/MIB, "active", (logical-16*parity)/MIB)
    print("Short sectors", dict(roots_by_scope), "correction", correction, "parity", parity)
    for scope in ("instruction", "warp", "block", "field"):
        parity_reads = parity//2 if scope == "field" else parity
        result[scope] = 32*(common+roots_by_scope[scope]+correction+parity_reads)
    return result


def audit(workers, native):
    replay.audit(workers, native)
    tables = {}
    for point in replay.MANIFESTS:
        text = (workers/point/"assembly.txt").read_text()
        for raw in (False, True):
            widths = native_loads(text, raw)
            assert tables.setdefault(raw, widths) == widths
    common = streaming()
    old, new = (profile(raw, tables[raw], common) for raw in (False, True))
    assert (old["instruction"], new["instruction"]) == (544.375*MIB, 484.25*MIB)
    assert old["warp"]-new["warp"] == 34*MIB
    assert new["block"]-old["block"] == 10.34375*MIB
    assert new["field"]-old["field"] == 8*MIB+32*ring.FIELDS*(34959-32770)
    print("Scope, V MiB, raw MiB, change MiB, read change us at 320 and 160 GB/s")
    for scope, baseline in old.items():
        change = new[scope]-baseline
        print(scope, baseline/MIB, new[scope]/MIB, change/MIB, change/320000, change/160000)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all source, instruction and address checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("workers", type=Path)
    cli.add_argument("native", type=Path)
    args = cli.parse_args()
    audit(args.workers, args.native)
