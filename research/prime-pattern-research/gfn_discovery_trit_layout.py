"""Independent address labels for the CUDA column and middle cubic probes."""

from ast import Assign, literal_eval, parse
from collections import Counter
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent
FIELDS, PLANE = 17, 512 * 32
FORWARD, INVERSE = 4, 12
TILE_STRIDE = 8 * FIELDS * PLANE


def sources():
    """Tie the arithmetic masks and physical expressions to this version of the probe."""
    header = (ROOT / "gfn_discovery_trit_wings.cuh").read_text()
    host = (ROOT / "gfn_discovery_trit_wings.cpp").read_text()
    ast = parse((ROOT / "gfn_discovery_trit_pairing.py").read_text())
    masks = {stmt.targets[0].id: literal_eval(stmt.value) for stmt in ast.body
             if isinstance(stmt, Assign) and getattr(stmt.targets[0], "id", None) in ("FORWARD", "INVERSE")}
    actual = re.findall(r"Inverse \? 0b([01]+)u : 0b([01]+)u", header)
    assert actual == [(masks["INVERSE"][s].replace("W", "0"), masks["FORWARD"][s])
                      for s in (28, 29, 30)]
    compact = "".join(header.split())
    for text in (
        "constexprintfields=17,n=1<<21,leaves=n/8;", "constexprintplane=512*32,deep=leaves/2;",
        "return(group&1)*4;", "return(group&1)*12;", "(17-Depth)",
        "__shfl_xor_sync(0xffffffffu,upper?x[a]:x[b],16)",
        "constintgroup=lane>>4;constintmask=Inverse?inverse_mask(group):forward_mask(group);",
        "constintbase_row=Before!=Inverse?h*256+lane/32:group*16+mask;",
        "constintbase=column_slot(base_row*16+lane%16);",
        "constexprintstride=Before!=Inverse?256:16;",
        "constintpos=base^column_slot(i*stride);",
        "logical^(logical>>4)^((logical>>8)&16)",
        "((block/2)*fields+field)*plane+(block&1)*16+lane%16",
        "base[32*(row+32*i)]", "base[32*(output_row+32*i)]",
        "(lane&215)|((lane&8)<<2)|((lane&32)>>2)",
        "68*(lane>>4)+17*((i^mask)>>2)+(lane&15)",
        "17*(lane>>2)+(i^mask)", "17*(outer>>6)+(outer&15)+68*(i^mask)",
        "(physical%32)*16+physical/32",
        "((outer/32)*fields+field)*plane+physical*32+outer%32",
        "constexprintstride=8*fields*plane;",
        "return((i&Mask)^mask)*stride+(i&~Mask)*stride;",
        "x[i]=current[tile_offset<4>(i,forward_mask(row))];",
        "current[tile_offset<12>(i,inverse_mask(row))]=x[i];",
        "reorder<256,16>(x,scratch,lane,0,forward_mask(sub))",
        "reorder<16,1>(x,scratch,lane,0,0)", "reorder<1,16>(x,scratch,lane,0,0)",
        "reorder<16,256>(x,scratch,lane,inverse_mask(sub),0)",
    ):
        assert text in compact, text
    ordered = ("move<From,true>(x,scratch,lane,source);"
               "ifconstexpr(From==1||To==1)__syncwarp();else__syncthreads();"
               "move<To,false>(x,scratch,lane,destination);")
    assert ordered in compact
    assert "transpose<true,true>(x,scratch,lane);}__syncthreads();" in compact
    assert compact.count("__syncwarp();") == 1 and compact.count("__syncthreads();") == 2
    assert "block*16 + lane%16 + row*4096" in host
    assert "line[(i^forward_mask(row))*256 + outer_lane(lane)]" in host
    assert "line[(i^inverse_mask(row))*256 + outer_lane(lane)]" in host


def flat(address):
    plane, local = divmod(address, PLANE)
    tile, field = divmod(plane, FIELDS)
    assert 0 <= tile < 128
    return field, 4096 * (local // 32) + tile * 32 + local % 32


def outer(lane):
    return (lane & 215) | ((lane & 8) << 2) | ((lane & 32) >> 2)


def sectors(warp):
    assert len(set(warp)) == 32
    return len({x // 8 for x in warp}), len({x // 32 for x in warp})


def tile_offset(i, template_mask, row_mask):
    return ((i & template_mask) ^ row_mask) * TILE_STRIDE + (i & ~template_mask) * TILE_STRIDE


def global_maps():
    # The field and tile are independent high digits, always aligned to 128 bytes.
    planes = {(tile * FIELDS + field) * PLANE for tile in range(128) for field in range(FIELDS)}
    assert planes == set(range(0, FIELDS << 21, PLANE))
    assert {outer(lane) for lane in range(256)} == set(range(256))
    assert {(p % 32) * 16 + p // 32 for p in range(512)} == set(range(512))
    counts = Counter()
    for inverse in (False, True):
        offsets = set()
        for block in (254, 255):
            for warp in range(16):
                for i in range(16):
                    addresses = []
                    for lane in range(32 * warp, 32 * warp + 32):
                        h = (lane >> 4) & 1
                        row = lane // 16 if inverse else warp + 16 * h
                        base = ((block // 2) * FIELDS + 16) * PLANE + (block & 1) * 16 + lane % 16
                        addr = base + 32 * (row + 32 * i)
                        want = (row + 32 * i) * 4096 + 16 * block + lane % 16
                        assert flat(addr) == (16, want) and want % 8 == lane % 8
                        offsets.add(addr % PLANE)
                        addresses.append(addr)
                    counts["column", *sectors(addresses)] += 1
        assert offsets == set(range(PLANE))

    for mask in (FORWARD, INVERSE):
        for physical in (0, 32):
            row = (physical % 32) * 16 + physical // 32
            row_mask = mask * (row & 1)
            seen = set()
            for warp in range(8):
                for i in range(16):
                    j = i ^ row_mask
                    offset = tile_offset(i, mask, row_mask)
                    assert offset == j * TILE_STRIDE
                    addresses = []
                    for lane in range(32 * warp, 32 * warp + 32):
                        u = outer(lane)
                        base = ((u // 32) * FIELDS + 16) * PLANE + physical * 32 + u % 32
                        addr = base + offset
                        assert flat(addr) == (16, physical * 4096 + 256 * j + u)
                        seen.add(256 * j + u)
                        addresses.append(addr)
                    counts["middle", *sectors(addresses)] += 1
            assert seen == set(range(4096))
    last = (TILE_STRIDE - 1) + tile_offset(15, FORWARD, 0)
    assert last == len(planes) * PLANE - 1 < 2**31
    wrong = sum(tile_offset(i, FORWARD, INVERSE) != (i ^ INVERSE) * TILE_STRIDE for i in range(16))
    assert wrong == 8
    print("Last global address, mismatched template errors", last, wrong)
    assert counts == {("column", 4, 2): 1024, ("middle", 4, 2): 512}
    print("Global warp samples, sectors and lines", counts, "words per pass", len(planes) * PLANE)


def exchange():
    bad = 0
    for inverse in (False, True):
        result = set()
        for lane in range(512):
            upper = (lane >> 4) & 1
            peer = lane ^ 16
            assert peer // 32 == lane // 32 and peer % 16 == lane % 16
            for i in range(8):
                a, b = (2 * i, 2 * i + 1) if inverse else (i, i + 8)
                # Source expression at the sending lane, then the receiving assignment.
                sent = (peer, a if peer & 16 else b)
                expected = (peer, b if upper else a)
                assert sent == expected
                pair = (sent, (lane, b)) if upper else ((lane, a), sent)
                wrong = lane ^ 8
                bad += (wrong, a if wrong & 16 else b) != expected
                for j, source in enumerate(pair):
                    dest = i + 8 * j if inverse else 2 * i + j
                    sl, si = source
                    bit = (sl >> 4) & 1
                    if inverse:
                        assert (si // 2, si % 2, bit) == (dest % 8, upper, dest // 8)
                    else:
                        assert (si % 8, si // 8, bit) == (dest // 2, upper, dest % 2)
                    result.add(source)
        assert len(result) == 8192
    assert bad == 8192
    print("Changed peer labels", bad)


def column_slot(logical):
    return logical ^ (logical >> 4) ^ ((logical >> 8) & 16)


def position(stride, lane, i, mask):
    """Return device scratch word and independent logical register label."""
    j = i ^ mask
    if stride == 256:
        u = outer(lane)
        vector = 17 * (u >> 6) + (u & 15) + 68 * j
        return 4 * vector + ((u >> 4) & 3), 256 * j + u
    if stride == 16:
        vector = 68 * (lane >> 4) + 17 * (j >> 2) + (lane & 15)
        return 4 * vector + i % 4, 256 * (lane // 16) + 16 * j + lane % 16
    if stride == 1:
        return 4 * (17 * (lane >> 2) + j) + lane % 4, 16 * lane + j
    h = (lane >> 4) & 1
    row = h * 256 + i * 16 + lane // 32 if stride == "outer" else (lane // 16) * 16 + j
    tag = 16 * row + lane % 16
    base_row = h * 256 + lane // 32 if stride == "outer" else (lane // 16) * 16 + mask
    register_stride = 256 if stride == "outer" else 16
    pos = column_slot(16 * base_row + lane % 16) ^ column_slot(i * register_stride)
    assert pos == column_slot(tag)
    return pos, tag


def mapping(stride, mask):
    column = isinstance(stride, str)
    lanes = 512 if column else 256
    width = 4 if stride == 16 else 1
    owners = {}
    groups = 0
    bad = 0
    for first in range(0, lanes, 32 // width):
        for r in range(0, 16, width):
            banks = []
            for lane in range(first, first + 32 // width):
                change = mask * ((lane // 16) & 1)
                for i in range(r, r + width):
                    addr, label = position(stride, lane, i, change)
                    assert 0 <= addr < (8192 if column else 4352)
                    assert addr not in owners and addr % width == i % width
                    owners[addr] = (lane, label)
                    banks.append(addr % 32)
                    bad += label != position(stride, lane, i, 0)[1]
            assert len(set(banks)) == 32, (stride, mask, first, r)
            groups += 1
    assert {label for _, label in owners.values()} == set(range(lanes * 16))
    assert bad == (lanes * 8 if mask else 0)
    return owners, groups


def contacts(source, target, check_labels=True):
    assert source.keys() == target.keys()
    cross = different = 0
    for addr, (writer, label) in source.items():
        reader, expected = target[addr]
        assert not check_labels or expected == label
        cross += writer // 32 != reader // 32
        different += writer != reader
    return different, cross


def transposes():
    groups = 0
    for mask in (FORWARD, INVERSE):
        outer_map, g = mapping("outer", 0)
        inner_map, h = mapping("inner", mask)
        groups += g + h
        lanes, cross = contacts(outer_map, inner_map)
        assert cross > 0
        print("Column mask, cross-lane, cross-warp", mask, lanes, cross)

    previous = None
    for src, dst, a, b in ((256, 16, 0, FORWARD), (16, 1, 0, 0),
                            (1, 16, 0, 0), (16, 256, INVERSE, 0)):
        stores, g = mapping(src, a)
        loads, h = mapping(dst, b)
        groups += g + h
        lanes, cross = contacts(stores, loads)
        local = 1 in (src, dst)
        assert lanes > 0 and (cross == 0) == local
        if previous is not None:
            # The last reader of a scratch address must finish before the next write.
            changed, across = contacts(previous, stores, check_labels=False)
            assert changed == across == 0
            # Perturb lane ownership while keeping coverage and alignment.
            wrong = {address: (lane ^ 32, tag) for address, (lane, tag) in stores.items()}
            assert contacts(previous, wrong, check_labels=False) == (4096, 4096)
            print("Reuse before stride", src, "changed lanes, cross-warp", changed, across)
        previous = loads
        print("Middle strides, cross-lane, cross-warp", src, dst, lanes, cross)
    print("Conflict-free scratch service groups", groups)


def roots():
    counts = Counter()
    for start in (1, 5, 9, 13):
        for local in range(4):
            d = start + local
            for j in range(1 << d):
                group, g = divmod(j, 1 << local)
                offset = 0 if start < 9 else 512
                slot = (1 << d) - offset + (g << start) + group
                assert 0 <= slot < (512 if start < 9 else 131072 - 512)
                # Undo the table transpose to recover the logical node.
                high, low = divmod(slot + offset - (1 << d), 1 << start)
                assert low * (1 << local) + high == j
                swap = reverse = False
                if start > 1:
                    reverse = bool((FORWARD >> (3 - local)) & 1 and group & 1)
                    swap = bool((INVERSE >> (3 - local)) & 1 and group & 1)
                    reverse |= local == 3 and bool(g & 2)
                    swap |= (local == 2 and bool(g & 1)) or (local == 3 and bool(g & 2))
                assert swap == (d >= 5 and bool((j >> (local & 1)) & 1))
                assert reverse == (swap and bool(local & 1))
                if d < 4:
                    assert slot == (1 << d) + 2 * g + group < 16
                counts[start] += 1
    assert sum(counts.values()) == 131070
    assert 32768 + 12672 + 2 * 9344 == 64128
    print("Register-run root slots", counts, "staged spare bytes", 65536 - 64128)


def column_roots():
    """Root reads with shared broadcast, or 32-byte sectors for the global probe."""
    groups = Counter()

    def load(offsets, width, expected):
        assert len(offsets) == 32 and all(o % width == 0 and 0 <= o <= 9344 - width for o in offsets)
        assert len({o // 32 for o in offsets}) == expected
        lanes = 128 // width
        for i in range(0, 32, lanes):
            words = {(o + j) // 4 for o in offsets[i:i + lanes] for j in range(0, width, 4)}
            assert len({w % 32 for w in words}) == len(words)
            groups[width] += 1

    for warp in range(16):
        lanes = range(32 * warp, 32 * warp + 32)
        load([8] * 32, 8, 1)
        for root in (0, 1):
            load([8192 + root * 64 + 8 * (x & 7) for x in lanes], 8, 2)
        load([9216 + 16 * (x & 7) for x in lanes], 16, 4)
        for start in (1, 5):
            for local in range(4):
                d = start + local
                for g in range(1 << local):
                    base = (1 << d) + (g << start)
                    slots = [base + ((x >> 4) & 1 if start == 1 else x >> 4) for x in lanes]
                    for offset in (0, 4096):
                        load([offset + 8 * slot for slot in slots], 8, 1)
                    if d < 4:
                        load([8192 + 64 * slot + 8 * (x & 7)
                              for slot, x in zip(slots, lanes, strict=True)], 8, 4)
    print("Column root service groups by vector bytes", groups)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable address assertions")
    sources()
    global_maps()
    exchange()
    transposes()
    roots()
    column_roots()
