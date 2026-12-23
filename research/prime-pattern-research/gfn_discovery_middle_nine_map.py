"""Verify the compact nine-vector pitch against K's four middle exchanges.

For each warp-sized pair of g rows and each half of c, seven strips of
eight vectors start at 0,9,...,54. The last column fills their seven
gaps and slot 63. Its bank group is still (h+j) mod 8. All displacements
checked below are mathematical addresses, before compiler folding.
"""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import re


def check_source(path):
    if path is None:
        from gfn_discovery_centered_pair import variant
        from gfn_discovery_parity_kernel import rounded, sources

        source = variant(sources(), "skipped")[rounded.LAYOUT]
    else:
        source = path.read_text()
    header = "".join(source.split())
    for statement in (
        "int forward_mask(int t) { return (t&3)*4; }",
        "int inverse_mask(int t) { return (t&1)*8; }",
        "return (block>>1)^((block&1) ? 511 : 0);",
        "return 512+(physical%32)*16+physical/32;",
        "sizeof(TileWord)==16 && alignof(TileWord)==16",
        "return (lane & 215) | ((lane & 8)<<2) | ((lane & 32)>>2);",
        "const int logical = outer_lane(lane);",
        "return {17*(logical>>6)+(logical&15)+68*(i^mask),(logical>>4)&3};",
        "return {17*(lane>>2)+(i^mask),lane&3};",
        "return 68*(lane>>4)+17*((i^mask)>>2)+(lane&15);",
        "store_middle<From>(x,scratch,lane,from_mask);"
        "if constexpr (From==1 || To==1) __syncwarp(0xffffffffu);"
        "else __syncthreads(); load_middle<To>(x,scratch,lane,to_mask);",
    ):
        assert "".join(statement.split()) in header, statement
    assert header.count("scratch[vector_slot(lane,i,mask)]") == 2
    assert header.count("constautoaddr=scalar_slot<Stride>(lane,i,mask);") == 2
    middle = source.split("__launch_bounds__(256,3) middle(", 1)[1].split("\n}", 1)[0]
    body = "".join(middle.split())
    for statement in (
        "__shared__TileWordscratch[1088];", "physical=physical_row(blockIdx.x);",
        "row=row_start(physical);", "sub=row*16+lane/16;", "start=row*256+lane;",
        "permuted=outer_lane(lane);", "tile_offset(i,forward_mask(row))",
        "tile_offset(i,inverse_mask(row))",
    ):
        assert statement in body, statement
    assert re.findall(r"reorder<[^;]+;", body) == [
        "reorder<256,16>(x,scratch,lane,0,forward_mask(sub));",
        "reorder<16,1>(x,scratch,lane,0,(start&2)*4);",
        "reorder<1,16>(x,scratch,lane,0,0);",
        "reorder<16,256>(x,scratch,lane,inverse_mask(sub),0);",
    ]
    print("K header SHA256", sha256(source.encode()).hexdigest())


def check_masks():
    physical = [(b >> 1) ^ (511 if b & 1 else 0) for b in range(512)]
    rows = [512+16*(p % 32)+p//32 for p in physical]
    assert sorted(physical) == list(range(512)) and sorted(rows) == list(range(512, 1024))
    assert {(4*(row & 3), 8*(row & 1)) for row in rows} == {(0, 0), (4, 8), (8, 0), (12, 8)}
    for row in rows:
        for lane in range(256):
            sub = row*16+lane//16
            start = row*256+lane
            assert 4*(sub & 3) == 4*((lane//16) % 4)
            assert 8*(sub & 1) == 8*((lane//16) % 2)
            assert 4*(start & 2) == 4*(lane & 2)


def nine_slot(raw):
    """Map one logical word 256g + 16r + c to a compact shared word."""
    g, tail = divmod(raw, 256)
    r, c = divmod(tail, 16)
    h = 4*(g % 2)+r//4
    j = c % 8
    strip = h+9*j if j < 7 else (9*h-1) % 64
    return 4*(128*(g//2)+64*(c//8)+strip)+r % 4


def inverse_slot(word):
    vector, cell = divmod(word, 4)
    pair, within = divmod(vector, 128)
    half, strip = divmod(within, 64)
    j, h = divmod(strip, 9)
    if strip == 63:
        j, h = 7, 0
    elif h == 8:
        j, h = 7, j+1
    return 256*(2*pair+h//4)+16*(4*(h % 4)+cell)+8*half+j


def lane_slot(stride, lane, digit, mask):
    """Compute the address directly from the three different sets of lane bits."""
    index = digit ^ mask
    if stride == 1:
        h = (lane >> 2) & 7
        j = digit & 7
        low = 9*j+h if j < 7 else (9*h-1) & 63
        return 4*(128*(lane >> 5)+64*(index >> 3)+low)+(lane & 3)
    if stride == 256:
        outer = (lane & 215) | ((lane & 8) << 2) | ((lane & 32) >> 2)
        g, c = index, outer & 15
        k, cell = outer >> 6, (outer >> 4) & 3
    else:
        assert stride == 16 and mask % 4 == 0
        g, c = lane >> 4, lane & 15
        k, cell = index >> 2, digit & 3
    h = 4*(g & 1)+k
    j = c & 7
    low = (9*j+h*(1+((j+1) & 8))) & 63
    return 4*(128*(g >> 1)+64*(c >> 3)+low)+cell


def check_offsets(stride, row):
    if stride == 256:
        for i in range(16):
            assert row[i] == row[i % 2]+4*128*(i//2)
    elif stride == 1:
        for half in (0, 8):
            for j in range(7):
                assert row[half+j] == row[half]+4*9*j
        for j in range(8):
            assert row[8+j]-row[j] == row[8]-row[0]
        assert abs(row[8]-row[0]) == 4*64
    else:
        for i in range(0, 16, 4):
            assert row[i] % 4 == 0 and row[i:i+4] == list(range(row[i], row[i]+4))


def side(stride, masks):
    owners = {}
    addresses = []
    for lane, mask in enumerate(masks):
        # Reconstruct K's register assignment independently of the compact map.
        logical = lane
        if stride == 256 and bool(lane & 8) != bool(lane & 32):
            logical ^= 40
        group, offset = divmod(logical, stride)
        row = []
        for digit in range(16):
            raw = (16*group+(digit ^ mask))*stride+offset
            word = lane_slot(stride, lane, digit, mask)
            assert word == nine_slot(raw) and inverse_slot(word) == raw
            assert 0 <= word < 4096 and word not in owners
            owners[word] = lane
            row.append(word)
        check_offsets(stride, row)
        addresses.append(row)
    assert len(owners) == 4096
    width = 4 if stride == 16 else 1
    # One 128-byte transaction spans eight vector lanes or 32 scalar lanes.
    for first in range(0, 256, 32//width):
        for i in range(0, 16, width):
            banks = {word % 32 for row in addresses[first:first+32//width] for word in row[i:i+width]}
            assert len(banks) == 32
    return owners


def check_exchanges():
    plain = [0]*256
    forward = [4*((lane//16) % 4) for lane in range(256)]
    inverse = [8*((lane//16) % 2) for lane in range(256)]
    terminal = [4*(lane & 2) for lane in range(256)]
    exchanges = ((256, 16, plain, forward), (16, 1, plain, terminal),
                 (1, 16, plain, plain), (16, 256, inverse, plain))
    previous = None
    contacts = []
    for src, dst, put, get in exchanges:
        writer, reader = side(src, put), side(dst, get)
        if previous is not None:
            assert previous == writer, "scratch reused by another lane before synchronization"
        moved = sum(writer[w] != reader[w] for w in writer)
        cross = sum(writer[w]//32 != reader[w]//32 for w in writer)
        assert not cross or 1 not in (src, dst)
        contacts.append((moved, cross))
        previous = reader
    assert contacts == [(3968, 3584), (3840, 0), (3840, 0), (3968, 3584)]
    print("16,384 transfers, 1,024 bank groups, moved and cross-warp words", contacts)


def controls():
    # Wrapping an ordinary ninth pitch at column seven aliases seven vectors.
    broken = {(h+9*j) % 64 for h in range(8) for j in range(8)}
    assert len(broken) == 64-7
    # Dropping the outer lane swap still permutes the tile but halves bank coverage.
    for start in range(0, 256, 32):
        for digit in range(16):
            banks = {nine_slot(256*digit+lane) % 32 for lane in range(start, start+32)}
            assert len(banks) == 16
    print("Broken wrap loses 7 of 64 vectors, missing outer swap conflicts in 128 of 128 requests")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable address and ownership checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--header", type=Path, help="Archived K gfn_pair_transform.cuh")
    check_source(parser.parse_args().header)
    check_masks()
    check_exchanges()
    controls()
