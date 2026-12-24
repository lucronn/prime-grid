"""Address, bank and traffic screen for two-column 512-row primality-test squares."""

from collections import Counter

from gfn_discovery_middle_sectors import BANK, roots
from gfn_discovery_resident_cost import BLOCKS, FIELDS, MIB, N, PITCH, ROWS, columns, data_costs
from gfn_family_local128_cost import STEPS, WARPS, middle


def swap_bits(value, i, j):
    if ((value >> i) ^ (value >> j)) & 1:
        return value ^ (1 << i) ^ (1 << j)
    return value


def outer(lane):
    return swap_bits(swap_bits(lane, 2, 4), 3, 5)


def image(row, col):
    """One field. Four sectors of 4 rows x 2 columns cover an 8 x 4 line."""
    line = (col//4)*(ROWS//8)+row//8
    sector = 2*(row//4 % 2)+col//2 % 2
    return 32*line+8*sector+4*(col % 2)+row % 4


def contacts(words):
    return len({i//8 for i in words}), len({i//32 for i in words})


def global_ports():
    # Every quartet and every group of four columns is an aligned translation.
    assert {image(r, c) for r in range(8) for c in range(4)} == set(range(32))
    assert {outer(j) for j in range(256)} == set(range(256))
    controls = set()
    for r in range(0, ROWS, 4):
        masks = {(4*(p & 3), 8*(p & 1)) for p in
                 (16*(s % 32)+s//32 for s in range(r, r+4))}
        assert len(masks) == 1
        controls.update(masks)
    assert controls == {(0, 0), (4, 8), (8, 0), (12, 8)}
    for mask in {v for pair in controls for v in pair}:
        seen = set()
        for digit in range(16):
            for start in range(0, 512, 16):
                issued = set()
                for x in range(start, start+16):
                    j, b = divmod(x, 2)
                    col = outer(j)+256*(digit ^ mask)
                    addr = image(2*b, col)
                    assert addr % 2 == 0 and image(2*b+1, col) == addr+1
                    issued.update((addr, addr+1))
                assert len(issued) == 32 and contacts(issued) == (4, 2)
                seen.update(issued)
        assert seen == {image(r, c) for r in range(4) for c in range(PITCH)}
    # Splitting a 64-bit pair makes each scalar warp repeat all its sectors.
    for s in (0, 1):
        scalar = [image(2*(x % 2)+s, outer(x//2)) for x in range(32)]
        assert contacts(scalar) == (8, 4)
    # A one-row warp cannot fill a sector on this layout.
    assert contacts([image(0, j) for j in range(32)]) == (16, 8)
    for first in (0, 2):
        seen = set()
        for warp in range(2):
            for i in range(16):
                issued = {image(32*i+16*warp+r, first+c) for r in range(16) for c in range(2)}
                assert len(issued) == 32 and contacts(issued) == (4, 2)
                seen.update(issued)
        assert seen == {image(r, first+c) for r in range(ROWS) for c in range(2)}
    print("Regular field words, sectors and lines per direction at each port",
          N*FIELDS, N*FIELDS//8, N*FIELDS//16)


def middle_side(stride, mask):
    """One service group is 32 scalar lanes or eight four-word vector lanes."""
    tags, owners = {}, {}
    width = 4 if stride == 16 else 1
    for start in range(0, 512, 32//width):
        for first in range(0, 16, width):
            banks = set()
            for x in range(start, start+32//width):
                j, b = divmod(x, 2)
                lane = outer(j) if stride == 256 else j
                group, offset = divmod(lane, stride)
                for digit in range(first, first+width):
                    raw = (16*group+(digit ^ mask(j)))*stride+offset
                    g, tail = divmod(raw, 256)
                    row, c = divmod(tail, 16)
                    vec = 1092*b+68*g+17*(row//4)+c
                    word = 4*vec+row % 4
                    assert word < 8720 and word not in owners
                    assert width == 1 or word % 4 == digit % 4
                    banks.add(word % 32)
                    owners[word] = x
                    tags[word] = (b, raw)
            assert len(banks) == 32
    assert len(tags) == len(set(tags.values())) == 8192
    return tags, owners


def middle_banks():
    def plain(j):
        return 0

    routes = [(256, 16, plain, lambda j: 4*((j//16) % 4)),
              (16, 1, plain, lambda j: 4*(j & 2)),
              (1, 16, plain, plain),
              (16, 256, lambda j: 8*((j//16) % 2), plain)]
    previous = None
    crosses = []
    for src, dst, put, get in routes:
        tags, writer = middle_side(src, put)
        other, reader = middle_side(dst, get)
        assert tags == other
        if previous is None:
            initial = writer
        else:
            assert writer == previous
        crosses.append(sum(writer[w]//32 != reader[w]//32 for w in tags))
        previous = reader
    assert previous == initial and crosses[1:3] == [0, 0]
    print("Middle shared bytes and cross-warp words per exchange", 8720*4, crosses)


def handoff(row, col):
    logical = 256*((row >> 4) & 1)+16*(row >> 5)+(row & 15)
    return 2*(logical ^ ((logical >> 4) & 15) ^ (logical >> 8))+col


def exterior_banks():
    for inverse in (False, True):
        inner, outside = {}, {}
        for warp in range(2):
            for digit in range(16):
                banks_in, banks_out = set(), set()
                for lane in range(32):
                    row = 16*warp+2*((lane % 16)//2)+lane//16
                    col = lane % 2
                    other = swap_bits(row, 0, 4)
                    mask = 8*(row & 1) if inverse else 4*(row & 3)
                    logical = 16*row+(digit ^ mask)
                    index = 2*(logical ^ (((logical >> 4) ^ (logical >> 8)) & 15))+col
                    target = handoff(other+32*digit, col)
                    banks_in.add(index % 32)
                    banks_out.add(target % 32)
                    inner[index] = logical, col
                    outside[target] = (256*(other//16)+16*digit+other % 16, col)
                assert len(banks_in) == len(banks_out) == 32
        assert inner == outside and set(inner) == set(range(1024))
    edges = set()
    for g in range(32):
        assert len({handoff(g+32*t, c) % 32 for t in range(16) for c in range(2)}) == 32
        # One odd lane per row owns the saved record and shuffles to its even partner.
        rows = [g+32*t for t in range(16)]
        slots = {16*(r % 32)+r//32 for r in rows}
        assert len({r % 32 for r in rows}) == 1
        assert len({i % 32 for i in slots}) == 16
        edges.update(slots)
    assert edges == set(range(ROWS))
    print("Exterior slab and incoming edge bytes", 4*1024*FIELDS, 4*7*ROWS)


def side(row, col):
    return 1024*(col//2)+32*(row % 32)+16*(col % 2)+2*((row//32) % 8)+row//256


def auxiliary():
    # Adding four columns translates each of the old parity halves by 1,024 bytes.
    assert {side(r, c) for r in range(ROWS) for c in (0, 1)} == set(range(1024))
    for g in range(32):
        for first in (0, 2):
            warp = [g+32*t for t in range(16)]
            written = [side(r, first+c) for r in warp for c in range(2)]
            assert len({p//32 for p in written}) == 1
            assert len({p//16 for p in written}) == 2
            old = []
            for r in warp:
                u = (r*PITCH+first)//2
                pair = [side(*divmod(u+k, PITCH)) for k in (0, N//2)]
                assert pair[0] % 2 == 0 and pair[1] == pair[0]+1
                old.extend(pair)
            assert len({p//32 for p in old}) == 2
    starts = [2*(51*b+min(b, 8)) for b in range(BLOCKS+1)]
    assert starts[-1] == PITCH
    assert Counter(b-a for a, b in zip(starts, starts[1:])) == {104: 8, 102: 32}
    wrong = wrap = 0
    sample = tuple(range(1, 8))
    for first in starts[:-1]:
        for r in range(ROWS):
            previous = (r*PITCH+first-2) % N
            assert previous == ((r-int(first == 0)) % ROWS)*PITCH+(first-2) % PITCH
            wrong += previous != r*PITCH+(first-2) % PITCH
            rotated = tuple(-v if r == first == 0 else v for v in sample)
            sign = -1 if previous+2 >= N else 1
            assert rotated == tuple(sign*v for v in sample)
            wrap += sign < 0
    assert (wrong, wrap) == (512, 1)
    assert sum((c & 7) != (c & 1) for c in range(PITCH)) == 3072
    return (5*N//32+3*BLOCKS*ROWS//16)*32


def permute(i, base):
    return swap_bits(i, 0, 5 if base == 512 else 9)


def middle_roots():
    for base in (512, 8192):
        for i in range(base):
            j = permute(i, base)
            assert permute(j, base) == i and permute(base-1-i, base) == base-1-j
    counts = set()
    for r in range(0, ROWS, 4):
        for s in (0, 1):
            pair = [16*((r+2*b+s) % 32)+r//32 for b in (0, 1)]
            for group in range(16):
                rates = []
                for packed in (False, True):
                    requests = 0
                    for base, rows in ((512, pair), (8192, [16*p+group for p in pair])):
                        indices = [permute(i, base) if packed else i for i in rows]
                        for inverse in (0, 1):
                            sites = list(zip(*(roots(base, i, inverse) for i in indices), strict=True))
                            assert len(sites) == 8
                            for site in sites[:6 if inverse else 8]:
                                requests += len({address//32 for address in site})
                    rates.append(requests + 3*4 + 2)
                counts.add(tuple(rates))
    assert counts == {(70, 42)}
    print("Shallow pairs checked, ordinary and repacked sectors per warp", ROWS*8, counts)


def conversion():
    # Aligned 32-column tiles. Read one original row per warp, write one new
    # line (or side pair) per warp. The reverse conversion exchanges ports.
    for rows, shift in ((8, 2), (16, 1)):
        width = 1 << shift
        for r in range(rows):
            assert {c ^ (r << shift) for c in range(32)} == set(range(32))
        for first in range(0, 32, width):
            addresses, banks = set(), set()
            for t in range(rows):
                for c in range(first, first+width):
                    addresses.add(image(t, c) if rows == 8 else side(32*t, c))
                    banks.add(c ^ (t << shift))
            assert len(banks) == len(addresses) == 32
            assert min(addresses) % 32 == 0 and max(addresses)-min(addresses) == 31
    return 2*BANK*FIELDS+2*N*4+4*N*FIELDS*4


def budget(side_bytes):
    base, _, _ = data_costs()
    old_edge = sum(base.values())-base["roots"]+12090*32
    old_middle = 8*N*FIELDS+middle(True, False)
    baseline = (STEPS-1)*old_edge+STEPS*old_middle
    assert old_edge+old_middle == int(772.33770751953125*MIB)
    halo = 2*BLOCKS*ROWS*FIELDS*4
    exterior_warps = 2*WARPS+2*BLOCKS*FIELDS
    _, vector, split = columns(2)
    assert vector == 70*32
    # Allow four scalar header sectors and two extra rotated wing sectors per warp.
    # Retain the original standalone ends. Convert the full image in and out.
    setup = conversion()
    for sectors in (70, 42):
        for label, roots_cost in (("vector", vector), ("scalar", split)):
            edge = 8*N*FIELDS+halo+side_bytes+exterior_warps*(roots_cost+6*32)
            center = 8*N*FIELDS+WARPS*32*sectors
            bill = edge*(STEPS-1)+center*STEPS+setup
            space = baseline-bill
            print("Middle sectors, exterior root loads, MiB/step, interval saving %",
                  sectors, label, (edge+center)/MIB, 100*space/baseline)
            if sectors == 42 and label == "vector":
                assert 10*space >= baseline
                scalar_middle = space-STEPS*8*N*FIELDS
                assert scalar_middle < 0
                print("Split 64-bit middle data, interval saving %", 100*scalar_middle/baseline)
                print("Break-even spill bytes per middle thread across both row passes",
                      space/(STEPS*WARPS*16))
                print("Break-even spill bytes per exterior thread per regular pair",
                      space/((STEPS-1)*N))
            if label == "scalar":
                assert space < 0
    print("Auxiliary and interval conversion MiB", side_bytes/MIB, setup/MIB)


def cache_check():
    # Control counts from the six cold, dirty-drained traces in four_handoff.md.
    minimum = (2*N*FIELDS*4+2*N)//32
    assert minimum == 5_898_240
    for order, trace in (("phase", (6698724, 6606828, 6330880)),
                         ("striped", (6543872, 6330880, 6178572))):
        print(order, "ideal exterior data + draws savings at 320 GB/s in microseconds",
              *((sectors-minimum)/10000 for sectors in trace))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable address checks")
    global_ports()
    middle_banks()
    exterior_banks()
    middle_roots()
    budget(auxiliary())
    cache_check()
