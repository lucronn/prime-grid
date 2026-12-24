"""Independent address and traffic checks for consecutive 128-digit carry chains.

The checked unit is a 32-bit field word. Costs count source-level instructions
per warp and aligned regions touched by each instruction before any cache.
The middle reads four-word packets only at the external stride-256 ports.
"""

from collections import Counter


ROWS, TILES, COLS, FIELDS = 512, 128, 32, 11
PITCH = TILES*COLS
PLANE = ROWS*COLS
STRIDE = FIELDS*PLANE
SIZE = ROWS*PITCH


def column(chain):
    return 8*(chain//8) + 4*(chain % 2) + (chain % 8)//2


def logical(tile, col):
    chain = 8*(col//8) + 2*(col % 4) + (col//4) % 2
    return TILES*chain + tile


def location(j, mapped):
    row, rest = divmod(j, PITCH)
    if mapped:
        chain, tile = divmod(rest, TILES)
        col = column(chain)
    else:
        tile, col = divmod(rest, COLS)
    return tile*STRIDE + row*COLS + col


def outer(lane):
    return (lane & 215) + 4*(lane & 8) + (lane & 32)//4


def new_outer(lane):
    """Expand the combined (1,7) and (3,5) bit exchanges without calling outer."""
    return ((lane & 85) | ((lane & 2) << 6) | ((lane & 128) >> 6)
            | ((lane & 8) << 2) | ((lane & 32) >> 2))


def vector_start(g, group, mask):
    return (g & 127)*STRIDE + 8*(group ^ (mask >> 2)) + 4*(g >> 7)


def traffic(starts, width):
    """Sum distinct 32-byte sectors and 128-byte lines per warp instruction."""
    assert len(starts) % 32 == 0 and width in (1, 4)
    assert all(a % width == 0 for a in starts)
    sectors = lines = 0
    for i in range(0, len(starts), 32):
        warp = starts[i:i+32]
        # Every word vector lies entirely in its first sector and line.
        sectors += len({a//8 for a in warp})
        lines += len({a//32 for a in warp})
    return len(starts)//32, sectors, lines


def shared(starts, width):
    """A vector of width w has 32/w lanes in each 128-byte service group."""
    assert len(starts) % 32 == 0 and all(a % width == 0 for a in starts)
    step = 32//width
    for i in range(0, len(starts), step):
        banks = {(a+k) % 32 for a in starts[i:i+step] for k in range(width)}
        assert len(banks) == 32, "shared bank collision"
    return len(starts)//32, len(starts)//step


def middle_scratch(stride, mapped, inverse):
    """Recover the padded physical words in register-major order, including masks."""
    width = 4 if stride == 16 else 1
    ordered = []
    for i in range(0, 16, width):
        starts = []
        for lane in range(256):
            if stride == 256:
                g = new_outer(lane) if mapped else outer(lane)
                start = 4*(17*(g//64) + g % 16 + 68*i) + (g//16) % 4
            elif stride == 16:
                # row*16 contributes no mask bits.
                group = lane//16
                mask = 8*(group % 2) if inverse else 4*(group % 4)
                start = 4*(68*group + 17*((i ^ mask)//4) + lane % 16)
            else:
                assert stride == 1
                mask = 0 if inverse else (lane & 2)*4
                start = 4*(17*(lane//4) + (i ^ mask)) + lane % 4
            starts.append(start)
        assert shared(starts, width) == (8, 8*width)
        ordered.extend(a+k for a in starts for k in range(width))
    assert len(ordered) == len(set(ordered)) == 4096 and max(ordered) < 4*1088
    return ordered


def middle():
    lanes = list(map(new_outer, range(256)))
    assert sorted(lanes) == list(range(256))
    for lane, g in enumerate(lanes):
        exchanged = lane ^ 130 if ((lane >> 1) ^ (lane >> 7)) & 1 else lane
        assert g == outer(exchanged)
    before = middle_scratch(256, False, False)
    after = middle_scratch(256, True, False)
    for inverse in (False, True):
        inside = middle_scratch(16, False, inverse)
        deep = middle_scratch(1, False, inverse)
        assert set(before) == set(inside) == set(after) == set(deep)
    masks = Counter()
    physical = {(b//2) ^ (511 if b % 2 else 0) for b in range(512)}
    assert physical == set(range(512))
    for r in physical:
        row = 512 + 16*(r % 32) + r//32
        masks[False, 4*(row % 4)] += 1
        masks[True, 8*(row % 2)] += 1
    frequencies = {(False, i): 128 for i in (0, 4, 8, 12)}
    frequencies.update({(True, 0): 256, (True, 8): 256})
    assert masks == frequencies
    for mask in (0, 4, 8, 12):
        old, new, old_addresses, new_addresses = {}, {}, [], []
        for i in range(16):
            for lane in range(256):
                g = outer(lane)
                address = (g//32 + 8*(i ^ mask))*STRIDE + g % 32
                j = g + 256*(i ^ mask)
                assert location(j, False) == address
                old[before[i*256+lane]] = j
                old_addresses.append(address)
        for group in range(4):
            for lane, g in enumerate(lanes):
                addr = vector_start(g, group, mask)
                new_addresses.append(addr)
                for k in range(4):
                    i = 4*group + k
                    j = logical(addr//STRIDE, addr % 32 + k)
                    assert j == g + 256*(i ^ mask) and location(j, True) == addr+k
                    new[after[i*256+lane]] = j
        # Identical tags at each shared word reproduce the old stride-16
        # inputs. After the inverse transpose the same relation runs backwards.
        assert old == new and sorted(new.values()) == list(range(PITCH))
        assert traffic(old_addresses, 1) == (128, 512, 256)
        assert traffic(new_addresses, 4) == (32, 512, 512)
        assert len({a//32 for a in old_addresses}) == 128
        # A packet instruction has four eight-lane service groups.
        for j in range(0, len(new_addresses), 8):
            addresses = new_addresses[j:j+8]
            assert len({a//8 for a in addresses}) == len({a//32 for a in addresses}) == 4
        lines = Counter(a//32 for a in new_addresses)
        assert len(lines) == 128 and set(lines.values()) == {8}
        assert all(len({a//32 for a in new_addresses[j:j+32]}) == 16
                   for j in range(0, len(new_addresses), 32))
        assert len({a//8 for a in new_addresses}) == 512
    print("Middle per field and row per direction, warp instructions/sectors/lines",
          traffic(old_addresses, 1), traffic(new_addresses, 4))
    print("New port, distinct lines per row and summed line requests", len(lines), 512)
    print("Middle scratch per row, both directions, 4 transposes, instructions/groups",
          4*(128+32), 4*(128+128))


def columns():
    assert sorted(map(column, range(COLS))) == list(range(COLS))
    seen = set()
    wing_faults = 0
    roots = set()
    for t in range(TILES):
        for c in range(COLS):
            j = logical(t, c)
            assert location(j, True) == t*STRIDE+c
            seen.add(j)
            # Both half-jobs use the same degree as the logical data.
            assert j % 8 == t % 8
            for half in range(2):
                # Base two is selected by the upper half of the physical warp.
                # A base-one inverse join ignores that half.
                front, back = 8*(2+half)+(t & 7), 1+(t & 7)
                assert (front-16, back-1) == (8*half + j % 8, j % 8)
                assert front//8 == 2+half
                roots.add((front-16, back-1))
            wing_faults += j % 8 != c % 8
    assert len(seen) == PITCH and wing_faults == 3584 and len(roots) == 16
    # Row and field origins fill disjoint 32-word lines of every tile.
    bases = {f*PLANE + r*COLS for f in range(FIELDS) for r in range(ROWS)}
    assert bases == set(range(0, STRIDE, COLS))
    assert TILES*len(bases)*COLS == FIELDS*SIZE
    for inverse in (False, True):
        image = {}
        for stride in (256, 16):
            tags, global_sites = {}, []
            for i in range(16):
                starts = []
                for lane in range(512):
                    other = (lane & 239) | ((lane & 16) << 4) | ((lane & 256) >> 4)
                    local = other if stride == 256 else lane
                    c, row = local % 16, local//16
                    assert c == (lane ^ 16) % 16  # Warp exchange stays in this column.
                    # Compare a complete transfer tag, including both root row
                    # indices and the other register displaced by the mask.
                    mask = 0
                    if stride == 16:
                        mask = 8*(row % 2) if inverse else 4*(row % 4)
                        tag = c, 2+row//16, 32+row, i ^ mask
                    else:
                        tag = c, 2+other//256, 32+16*(lane//16 % 2)+i, row % 16
                    raw = (16*(local//stride)+(i ^ mask))*stride + local % stride
                    address = raw ^ (raw >> 4) ^ ((local >> 4) & 16)
                    starts.append(address)
                    tags[address] = tag
                    global_sites.append(32*(row+32*i)+c)
                assert shared(starts, 1) == (16, 16)
            assert sorted(tags) == list(range(8192))
            assert len(set(global_sites)) == 8192
            assert all(a % 32 < 16 for a in global_sites)
            assert traffic(global_sites, 1) == (256, 1024, 512)
            image[stride] = tags
        assert image[16] == image[256]
    print("All field words, wrong lane-based wing tags per row", FIELDS*SIZE, wing_faults)
    print("Cooperative half-column per port, instructions/sectors/lines, shared groups",
          traffic(global_sites, 1), 256)


def controls():
    # Forgetting the new middle coordinate at one end breaks tag identity.
    assert sum(outer(lane) != new_outer(lane) for lane in range(256)) == 128
    assert sum(logical(t, c) != 128*c + t for c in range(32) for t in range(128)) == 3072
    assert all(vector_start(g, 0, 4) != vector_start(g, 0, 8) for g in range(256))
    assert all(vector_start(g, 0, 0) != vector_start(g ^ 128, 0, 0) for g in range(256))
    # With no exchange, a warp covers twice as many sectors.
    assert traffic([vector_start(outer(l), 0, 0) for l in range(32)], 4) == (1, 32, 32)
    try:
        shared([4*(i % 4) for i in range(32)], 4)
    except AssertionError as error:
        assert str(error) == "shared bank collision"
    else:
        raise AssertionError("missed a bank conflict")


def verify():
    if not __debug__:
        raise RuntimeError("Enable geometry checks")
    columns()
    middle()
    controls()
    print("Verified middle, shared transfers, column routing, wings and fault controls")


if __name__ == "__main__":
    verify()
