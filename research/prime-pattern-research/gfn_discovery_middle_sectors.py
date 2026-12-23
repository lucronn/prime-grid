"""Audit the K middle kernel's warp loads and block reuse before cache effects.

Count sectors per instruction on the archived sm_75 layout. The leader
comparison keeps each load site and broadcasts one word at a time. The
block union is a lower bound for unchanged operand addresses. The packed
inverse packet changes those addresses. Hardware timing remains separate.
"""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from pathlib import Path
import re

from gfn_discovery_centered_native import BINARIES
from gfn_discovery_resident_cost import FIELDS, MIB, ROWS, request
import gfn_discovery_signed_branch as branch
from gfn_discovery_torus_native import verify_digest
from gfn_skip_counts import MIDDLE, opcode
from gfn_skip_root_stalls import LOAD_BYTES


WARPS = 256//32
DEEP = 131072
ROOT_ROWS = (DEEP-2)//15
TWINS = 8*(DEEP+3*ROOT_ROWS+10-14*ROOT_ROWS)
TAIL = TWINS+16*7*ROOT_ROWS
UNIT = 8*(2+2*ROOT_ROWS)
BANK = TAIL+12*DEEP


def native_sites(body):
    """Bind each root site to the unrolled K listing and its native operand width."""
    assert len(body) == 1327 and body[-1] == "EXIT"
    assert not any(opcode(line).startswith(("BRA", "CALL", "SHFL")) for line in body)
    assert [i for i, op in enumerate(body) if op == "BAR.SYNC 0x0"] == [289, 1087]
    # R60 is the field bank. R58/62 point to the first single of each run.
    # R56/8, R64/66 point to their ordinary and mirrored twin strips.
    assert body[3] == f"MOV R60, {BANK:#x}"
    assert body[24] == "IMAD.WIDE R60, R61, R60, c[0x0][0x168]"
    assert body[65] == f"IADD3 R66, P1, R60, {TWINS:#x}, RZ"
    # R3 is zero-based. R4 includes the 8192 first index. The reflected
    # twin pointer starts at plane two, with the index direction reversed.
    assert body[26] == "IADD3 R52, R3, 0x200, RZ"
    assert body[260] == "LEA R4, R52, R11, 0x4"
    for base, bias, row, offsets in ((512, 0, 3, (37, 68, 76)),
                                     (8192, 8192, 4, (265, 292, 296))):
        prior = (base-2)//15
        values = (2+2*prior-bias, 7*prior-bias, 7*prior+3*base-1+bias)
        registers = (f"R{row}", f"R{row}", f"-R{row}")
        for i, register, value in zip(offsets, registers, values, strict=True):
            assert body[i].startswith("IADD3 ") and body[i].endswith(f", {register}, {value:#x}, RZ")
    assert body[486] == "LEA R31, R52, R7, 0x8"
    assert body[495] == "IMAD.WIDE R32, R31, 0x4, R60"
    expected = Counter({(8, 60, 0): 1, (4, 60, 4): 3, (8, 60, UNIT): 1})
    # R32 already includes 4*(DEEP + 256*row_index + lane).
    for plane in range(3):
        expected[4, 32, TAIL+4*DEEP*(plane-1)] += 1
    for base, single, normal, mirror in ((512, 58, 56, 8), (8192, 62, 64, 66)):
        for direction in (0, 1):
            expected[8, single, direction*base*8] += 1
            for plane in (direction, 2+direction, 4+direction, 6):
                expected[16, normal, 16*plane*base] += 1
                if plane >= 2:
                    expected[16, mirror, 16*(plane-2)*base] += 1
    actual = Counter()
    data = 0
    for i, line in enumerate(body):
        op = opcode(line)
        if not op.startswith("LDG."):
            continue
        assert not line.startswith("@")
        if 45 <= i <= 73 and i != 46:
            assert LOAD_BYTES[op] == 4
            data += 1
            continue
        match = re.fullmatch(r"\S+ R\d+, \[R(\d+)(?:\+(0x[0-9a-f]+))?\]", line)
        assert match, line
        actual[LOAD_BYTES[op], int(match[1]), int(match[2] or "0", 16)] += 1
    assert data == 16 and actual == expected
    return actual.total()


def native(archive):
    """Check both disassemblers, instruction bytes, compiler logs and source manifests."""
    branch.stage_cases(archive, False, ("skipped",), branch.variant)
    counts = set()
    for case in branch.CASES:
        folder = archive/(case+"_skipped")/"parity"
        digest = verify_digest(folder, BINARIES[case, "skipped"])
        with redirect_stdout(None):
            code, _ = branch.native.inspect(folder, expected_digest=digest)
        body, = [lines for name, lines in code.items() if "middle" in name]
        sites = native_sites(body[:body.index("EXIT")+1])
        counts.add(sites)
        print(case, "K cubin SHA256, root/header LDGs per warp", digest, sites)
    assert set(branch.CASES) == {"484", "538"} and counts == {40}


def roots(base, index, inverse):
    """All eight shallow LDGs for this index, with 30 scalar components."""
    prior = (base-2)//15
    yield 8*(2+2*prior+inverse*base+index)
    for plane in (inverse, 2+inverse, 4+inverse, 6):
        origin = TWINS+16*(7*prior+plane*base)
        yield origin+16*index
        if plane >= 2:
            yield origin+16*(base-1-index)


def shallow(base, row, warp, inverse):
    # A leader represents a whole warp at 512 and a half-warp at 8192.
    # An identical index always maps to the same address, mirrored or not.
    lanes = range(32*warp, 32*warp+32)
    indices = [row if base == 512 else row*16+t//16 for t in lanes]
    width = 32 if base == 512 else 16
    leaders = indices[::width]
    assert indices == [leaders[t//width] for t in range(32)]
    assert len(set(leaders)) == 32//width
    packets = [tuple(roots(base, i, inverse)) for i in leaders]
    sectors = []
    for size, site in zip((8,)+(16,)*7, zip(*packets, strict=True), strict=True):
        # Each site already reaches the minimum one sector before any shuffle.
        assert request(site, size) == 32
        sectors.append(site[0]//32)
    assert len(set(sectors)) == 8
    return sectors


def block(row):
    """Per-instruction requests and the union across all eight warps of one field."""
    first, second, deep = set(), set(), set()
    for warp in range(WARPS):
        for base, used in ((512, first), (8192, second)):
            forward = shallow(base, row, warp, 0)
            inverse = shallow(base, row, warp, 1)
            # Exactly the two depth-three common plane loads are repeated.
            assert forward[-2:] == inverse[-2:]
            assert set(forward) & set(inverse) == set(inverse[-2:])
            used.update(forward+inverse)
        for plane in range(3):
            start = TAIL+4*(plane*DEEP+256*row+32*warp)
            addresses = range(start, start+128, 4)
            assert request(addresses, 4) == 4*32
            deep.update(offset//32 for offset in addresses)
    assert (len(first), len(second), len(deep)) == (14, 106, 96)
    # q and -q share sector zero. The inverse 8192 single plane ends just
    # before the unit, in sector 4369 with its last two entries.
    assert UNIT//32 == 4369 and UNIT%32 == 16
    assert (UNIT//32 in second) == (row == ROWS-1)
    union = first | second | deep | {0, UNIT//32}
    assert len(union) == 218-int(row == ROWS-1)
    return len(union)


def packed_inverse():
    """Stage eight vectors in unused padding slots before an existing block barrier."""
    # Every scalar and vector transpose touches only the first 16 slots of
    # a 17-slot row. Varying the mask permutes the digit positions.
    live = {17*r+c for r in range(64) for c in range(16)}
    outer = [(t&215) | ((t&8)<<2) | ((t&32)>>2) for t in range(256)]
    assert sorted(outer) == list(range(256))
    for mask in (0, 4, 8, 12):
        scalar = {17*(t>>6)+(t&15)+68*(i^mask) for t in outer for i in range(16)}
        unit = {17*(t>>2)+(i^mask) for t in range(256) for i in range(16)}
        vector = {68*(t>>4)+17*((i^mask)>>2)+(t&15) for t in range(256) for i in range(0, 16, 4)}
        assert scalar == unit == vector == live
    slots = [16+17*t for t in range(8)]
    assert set(slots).isdisjoint(live) and max(slots) < 1088
    assert {4*s%32+j for s in slots for j in range(4)} == set(range(32))
    # Fill the unused first[17488:25680] after the unit root in each
    # existing bank. Each record holds seven twins, a single and q/-q.
    start = 17488*8
    end = start+128*ROWS
    assert UNIT+8 <= start < end == 25680*8 <= TWINS
    assert BANK%128 == start%128 == 0 and 7*16+8+8 == 128
    packed = request(range(start, start+128, 16), 16)//32
    baseline = WARPS*(8+1)
    assert (baseline, packed) == (72, 4)
    print("Inverse 512 plus nq sectors/block, K and packed", baseline, packed,
          "bytes populated in existing banks", (end-start)*FIELDS,
          "MiB saved/step", (baseline-packed)*32*ROWS*FIELDS/MIB)


def audit():
    assert (ROWS, FIELDS, MIDDLE, BANK) == (512, 11, ROWS*FIELDS*WARPS, 2831232)
    physical = [(b>>1) ^ (511 if b&1 else 0) for b in range(ROWS)]
    rows = [(p%32)*16+p//32 for p in physical]
    assert sorted(rows) == list(range(ROWS))
    distinct = sum(block(row) for row in rows)
    # A first 64-bit header read and three scalar reloads, one unit load,
    # four groups of 8 shallow loads and three lane-private deep planes.
    sectors = 4+1+4*8+3*4
    shuffles = 4*(8+7*16)//4
    assert sectors == 49 and shuffles == 120
    per_sector = MIDDLE*32/MIB
    saved = (ROWS*WARPS*sectors-distinct)*FIELDS*32/MIB
    print("K root/header sectors per warp, per block, MiB/step",
          sectors, WARPS*sectors, sectors*per_sector)
    print("Leader-only LDG sites and sectors saved 0, word shuffles per warp and step",
          shuffles, shuffles*MIDDLE)
    print("Common planes plus repeated nq, ceiling MiB/step", (2*2+3)*per_sector)
    print("Sum of unique block sectors per field, block with unit alias, reuse ceiling MiB/step",
          distinct, rows.index(511), saved)
    packed_inverse()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable sector and archive checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    native(parser.parse_args().archive)
    audit()
