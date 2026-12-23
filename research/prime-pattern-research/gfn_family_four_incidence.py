"""Column and middle handoffs for the unsplit fourth-power staged dispatch.

Hold column ownership and epoch order fixed, give each middle job one owner,
and assume no duplicate work, compression or inter-CTA signaling between grid
handoffs. A kernel return ends the lifetime of registers and shared memory.
The storage ceilings below grant a hypothetical persistent kernel instead.
"""

from collections import Counter
from hashlib import sha256
import re
from struct import pack

from gfn_fourth_link import panels, port_data
from gfn_fourth_port import column, rounded


FIELDS = 11
TILES = 128
ROWS = 512
BLOCKS = 40
PLANE = 16_384
SHARED = 65_536
STAGED = 55_008
IMAGE = FIELDS*TILES*PLANE*4


def geometry(header):
    """Factor an address into (tile, field, row, half, word) on both paths."""
    for term in (
        "const int inside = lane%16+(lane/16)*32;",
        "constexpr int input_pitch = 32;", "constexpr int output_pitch = 32;",
        "return (block>>1)^((block&1) ? 511 : 0);",
        "return 512+(physical%32)*16+physical/32;",
        "return (lane & 215) | ((lane & 8)<<2) | ((lane & 32)>>2);",
        "((permuted/32)*fields+field)*16384+physical*32+permuted%32",
        "constexpr int stride = 8*fields*16384;",
        "data[pos+tile_offset(i,forward_mask(row))]",
        "data[pos+tile_offset(i,inverse_mask(row))]",
        "__shared__ TileWord scratch[1088];", "sizeof(TileWord)==16",
    ):
        assert term in header, term
    for i in range(16):
        assert f"src[(Inverse ? inside : outside)+{i}*32*input_pitch]" in header
        assert f"dst[(Inverse ? outside : inside)+{i}*32*output_pitch]" in header

    # Column inside addresses span every row of one fixed (tile,field,half).
    for half in (0, 1):
        offsets = {16*half+lane%16+(lane//16)*32+i*1024
                   for lane in range(512) for i in range(16)}
        assert offsets == {32*p+16*half+j for p in range(ROWS) for j in range(16)}
    physical = [(b >> 1) ^ (511 if b & 1 else 0) for b in range(ROWS)]
    assert sorted(physical) == list(range(ROWS))
    starts = [512+(p%32)*16+p//32 for p in physical]
    assert sorted(starts) == list(range(512, 1024))
    # The row and field supply a common offset. Check all masks on the
    # remaining two coordinates without materializing a full 88 MiB image.
    for mask in {(row & 3)*4 for row in starts} | {(row & 1)*8 for row in starts}:
        seen = set()
        for lane in range(256):
            permuted = (lane & 215) | ((lane & 8) << 2) | ((lane & 32) >> 2)
            for i in range(16):
                step = mask+(i & 3)
                if i & 4:
                    step += -4 if mask & 4 else 4
                if i & 8:
                    step += -8 if mask & 8 else 8
                assert step == i ^ mask
                seen.add((permuted//32+8*step, permuted%32))
        assert seen == {(t, j) for t in range(TILES) for j in range(32)}
    assert PLANE == ROWS*32
    edges = FIELDS*(2*TILES)*ROWS
    assert edges*16*4 == IMAGE
    print("Per direction, column jobs, middle jobs, edges, words",
          FIELDS*2*TILES, FIELDS*ROWS, edges, edges*16)


def dispatch(data):
    source = data[column.HEADER]
    for term in ("(word&0x00ffe008u)<<1", "sizeof(Staged)==55008", "block_threads==1024",
                 "if (epoch) grid.sync();", "barrier.sync 1, 512;", "epochs = 142;"):
        assert term in source, term
    table = data[column.TABLE]
    rows = [list(map(int, row.split(","))) for row in re.findall(r"\{([^{}]+)\}", table)]
    assert len(rows) == BLOCKS and all(len(row) == 143 for row in rows)
    raw = b"".join(pack("<143I36x", *row) for row in rows)
    assert sha256(raw).hexdigest() == column.REMAPPED
    jobs = set()
    by_field = [(Counter(), Counter()) for _ in range(FIELDS)]
    endpoints = [(set(), set()) for _ in range(FIELDS)]
    for block, row in enumerate(rows):
        for epoch, word in enumerate(row[:-1]):
            action = word & 3
            if not action:
                continue
            plane, offset = divmod((word & 0x00ffe008) << 1, PLANE)
            tile, field = divmod(plane, FIELDS)
            assert action in (1, 2) and tile < TILES and offset in (0, 16)
            assert (row[-1] >> (4*((word >> 2) & 1))) & 15 == field
            jobs.add((action, field, tile, offset))
            by_field[field][action-1][block] += 1
            if (action, epoch) in ((1, 141), (2, 0)):
                endpoints[field][action-1].add(block)
    assert len(jobs) == sum(sum(a.values())+sum(b.values()) for a,b in by_field)
    assert len(jobs) == 2*FIELDS*TILES*2
    # Every middle row waits for both final producers and supplies all
    # three first consumers. At least one neighbor on each side is remote.
    assert all(len(a) == 2 and len(b) == 3 for a,b in endpoints)
    print("Per field, forward owners at epoch 141, inverse owners at epoch 0", 2, 3)
    return by_field


def ceilings(by_field):
    # All 512 middle rows have the same owner weights in a field. Allow
    # arbitrarily unbalanced work and first ignore every capacity limit.
    maxima = [sum(max(counts.values()) for counts in direction)
              for direction in zip(*by_field, strict=True)]
    joint = sum(max((a+b).values()) for a,b in by_field)
    print("Separate and joint local half-column maxima", *maxima, joint,
          "joint percent", 100*joint/(4*FIELDS*TILES))
    owners = [len(set().union(*direction)) for direction in zip(*by_field, strict=True)]
    assert owners == [38, 40]
    # Across the two mandatory global cuts each retained word eliminates
    # one store and one load. Count logical bytes, independent of caches.
    print("Owner counts", *owners, "baseline handoff bytes", 4*IMAGE)
    for budget in (SHARED-STAGED, SHARED, SHARED+4*65_536):
        saved = 2*sum(owners)*budget
        print("Bytes per block, maximum saved bytes, percent, remaining floor",
              budget, saved, 100*saved/(4*IMAGE), 4*IMAGE-saved)
    print("Middle scratch bytes, excess over staged slack", 1088*16, 1088*16+STAGED-SHARED)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable layout checks")
    payload = port_data(panels()["high"], False)
    geometry(payload[rounded.LAYOUT])
    ceilings(dispatch(payload))
