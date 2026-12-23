"""Map native V and raw shared accesses onto 32 four-byte banks, offline."""

from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
import re

import gfn_skip_held_replay as replay
from gfn_direct_sass import path
from gfn_ring_banks import offsets, wavefronts
from gfn_skip_counts import CARRIES, COLUMNS, MIDDLE, TILES, opcode
from gfn_skip_divide8_sass import trace
from gfn_skip_root_stalls import walk
from gfn_skip_slope_counts import target
from gfn_warp_vector import outer_lane, physical


WIDTH = {"LDS.U": 1, "LDS.U.64": 2, "LDS.U.128": 4, "STS": 1, "STS.64": 2}
COLUMN_OPS = ["STS"]*16 + ["LDS.U"]*16
MIDDLE_OPS = (["STS"]*16 + ["LDS.U.128"]*4 + ["STS.128"]*4 + ["LDS.U"]*16)*2


def shared(code):
    return [s for s in code if opcode(s).startswith(("LDS", "STS"))]


def operand(line):
    """Return the native base operand and byte displacement of one carry instruction."""
    match = re.search(r"\[(?:(R\d+(?:\.X\d+)?)\+?)?(0x[0-9a-f]+)?\]", line)
    assert match and not line.startswith("@")
    return opcode(line), match[1], int(match[2] or "0", 16)


def native_carry(code, raw):
    """Bind the source index classes to every regular carry operand and width."""
    gate = 94 if raw else 85
    dispatch, end, start = (target(code[gate+i]) for i in (0, 3, 5))
    inverse, held, leave = [target(code[i]) for i in range(dispatch, dispatch+20) if opcode(code[i]) == "BRA"]
    assert end == leave
    forward = dispatch+15
    assert not shared(code[end:])
    routes = (False, True) if raw else (False,)
    for helper in routes:
        for pc in (forward, held, inverse):
            lines = shared(code[i] for i in walk(code, pc, end, helper))
            assert [opcode(s) for s in lines] == COLUMN_OPS and not any(s.startswith("@") for s in lines)
        visits = shared(code[i] for i in walk(code, start, end, helper))
        assert visits == shared(code[start:dispatch])
    accesses = Counter(map(operand, visits))
    expected = []
    if raw:
        assert code[536:538] == ["IMAD.SHL.U32 R7, R20, 0x8, RZ", "LOP3.LUT R7, R7, 0x38, RZ, 0xc0, !PT"]
        assert code[654] == "IADD3 R35, R42, R51, R58"
        assert code[694] == "IADD3 R27, R27, R42, R58"
        for j in range(6):
            expected += [("LDS.U.64", "R7", base+64*j) for base in (0x31c0, 0x3368)]
            expected += [("STS", "R35.X4", 4+0x840*j), ("LDS.U", "R27.X4", 0x840*j)]
        expected += [("LDS.U.64", None, addr) for addr in (0x3360, 0x34e8)]
        expected += [("LDS.U.128", None, addr) for addr in (0x3340, 0x3350, 0x34f0, 0x3500)]
        # Outside the regular price, the bootstrap warp publishes two slots per row.
        cold = shared(code[347:358])
        assert sorted(map(operand, cold)) == [("STS", "R39.X4", j*0x840) for j in range(6)]
    else:
        assert code[768] == "SEL R16, R25, R0, !P0"
        assert code[776] == "LOP3.LUT R46, R25, 0x10, RZ, 0x3c, !PT"
        assert code[778] == "@P0 IADD3 R46, R0, -0x1, RZ"
        for addr in (0, 0x1100):
            expected += [("STS.64", "R16.X8", addr), ("LDS.U.64", "R26", addr)]
        for j in range(11):
            addr = 0x2200+0x880*j
            expected += [("STS", "R16.X4", addr), ("LDS.U", "R46", addr)]
    assert accesses == Counter(expected)
    # V's two multipliers schedule the final scalar loads in different orders.
    return accesses


def kernel_accesses(text, raw):
    prefixes = replay.wings.WINGS if raw else replay.wings.ORIGINAL
    kernels = replay.wings.group(text, prefixes[:2])
    carries = []
    for name, code in kernels.items():
        if "pipeline" in name:
            carries.append(native_carry(code, raw))
            continue
        phase = "middle" if "6middle" in name else ("inverse" if "ILb1E" in name else "forward")
        expected = MIDDLE_OPS if phase == "middle" else COLUMN_OPS
        assert [opcode(s) for s in shared(code)] == expected
        assert not any(s.startswith("@") for s in shared(code))
        if raw:
            for first in (False, True):
                pcs = trace(code, phase, True, first)
                assert shared(code[i] for i in pcs) == shared(code)
        else:
            # Expand V's two-trip loops before checking the dynamic multiplicities.
            counts, _, _ = path(code[:code.index("EXIT")+1])
            assert {k: n for k, n in counts.items() if k.startswith(("LDS", "STS"))} == Counter(expected)
    assert len(carries) == 2 and carries[0] == carries[1]
    return carries[0]


def carry(accesses, raw):
    """Replay both tile parities and every warp, retaining one width per instruction."""
    waves = Counter()
    totals = Counter()
    for tile in range(2):
        for warp in range(16):
            if raw:
                put, get = offsets(warp, tile)
                # STS has the extra +4 byte offset in its instruction.
                put = [i-1 for i in put]
            else:
                edge = 512+16*tile+warp
                interior = list(range(32*warp, 32*warp+31))
                put, get = interior+[edge], [edge ^ 16]+interior
            total = 0
            for op, base, disp in accesses:
                width = WIDTH[op]
                size = 4*width
                assert disp % size == 0
                if base is None:
                    relative = [0]*32
                elif base == "R7":
                    relative = [i & 7 for i in range(32)]
                else:
                    relative = put if op.startswith("STS") else get
                positions = [i+disp//size for i in relative]
                assert min(positions) >= 0 and (1+max(positions))*size <= (13584 if raw else 32640)
                if op.startswith("STS"):
                    assert len(set(positions)) == 32
                group = 32//width
                unique = sum(len(set(positions[j:j+group])) for j in range(0, 32, group))
                count = wavefronts(positions, width)
                assert width <= count <= width+1
                total += count
                totals["lane bytes"] += size
                totals["distinct bytes"] += len(set(positions))*size
                totals["subgroup bytes"] += unique*size
                totals["extra waves"] += count-width
            waves[total] += 1
    assert waves == (Counter({56:32}) if raw else Counter({56:30, 41:2}))
    print("Regular carry sites", len(accesses), "waves over 32 cases", dict(waves),
          "means", {key: n/32 for key, n in totals.items()})
    return sum(k*n for k, n in waves.items())*(CARRIES*TILES//32)


def address(raw, middle, stride, lane, digit):
    """Shared word number for the source-defined transpose and masked digit."""
    if stride == 256:
        if middle:
            lane = outer_lane(lane)
        else:
            lane = (lane & 239) | ((lane & 16) << 4) | ((lane & 256) >> 4)
    group, col = divmod(lane, stride)
    word = (16*group+digit)*stride+col
    if not middle:
        return word ^ (word >> 4) ^ ((word >> 8) & 16)
    if not raw:
        return physical(word)
    # Raw's padded middle has 17 four-word slots per row.
    if stride == 256:
        return 4*(17*(lane//64)+lane%16+68*digit)+(lane//16)%4
    if stride == 16:
        return 4*(68*group+17*(digit//4)+col)+digit%4
    return 4*(17*(lane//4)+digit)+lane%4


def transforms(raw, middle):
    """Check the complete source address sets and every native-width subgroup."""
    lanes = 256 if middle else 512
    sequence = (256, 16, 1, 16, 256) if middle else (256, 16, 256)
    groups = 0
    for left, right in zip(sequence, sequence[1:]):
        sets = []
        for stride in (left, right):
            width = 4 if middle and stride == 16 else 1
            table = []
            for lane in range(lanes):
                j = lane//stride
                mask = 0
                if stride == 16:
                    if left > right and stride == right:
                        mask = 4*(j & 3)
                        if raw and not middle:
                            mask ^= 4*((j >> 3) & 2)
                    if left < right and stride == left:
                        mask = 8*(j & 1)
                elif stride == 1 and stride == right:
                    mask = 4*(j & 2)
                table.append([address(raw, middle, stride, lane, i ^ mask) for i in range(16)])
            used = {a for row in table for a in row}
            assert len(used) == 16*lanes and min(used) >= 0
            assert max(used) < 16*lanes+256*int(raw and middle)
            sets.append(used)
            for start in range(0, lanes, 32):
                for digit in range(0, 16, width):
                    positions = []
                    for row in table[start:start+32]:
                        base = row[digit]
                        assert base % width == 0 and row[digit:digit+width] == list(range(base, base+width))
                        positions.append(base//width)
                    assert wavefronts(positions, width) == width
                    groups += width
        assert sets[0] == sets[1]
    assert groups == 1024
    # The 512-thread test covers both directions, each issued on half the visits.
    return groups//(lanes//32)//(1 if middle else 2)


def audit(workers, native):
    replay.audit(workers, native)
    texts = [(workers/point/"assembly.txt").read_text() for point in ("one", "four")]
    for raw in (False, True):
        first, second = [kernel_accesses(text, raw) for text in texts]
        assert first == second
        print("Raw" if raw else "V")
        regular = carry(tuple(first.elements()), raw)
        middle = transforms(raw, True)*MIDDLE
        columns = transforms(raw, False)*2*COLUMNS*TILES
        print("Carry, middle, columns and total modeled waves", regular, middle, columns, regular+middle+columns)
    cold = [33*(i//2)+1-(i & 1) for i in range(32)]
    assert len(set(cold)) == 32 and wavefronts(cold, 1) == 2
    print("Raw bootstrap excess for the six scalar stores alone", 6*32)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable instruction and address checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("workers", type=Path)
    cli.add_argument("native", type=Path)
    args = cli.parse_args()
    audit(args.workers, args.native)
