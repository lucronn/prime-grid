"""Address-only replay of the 128-row inverse, local carry and forward pass.

One invocation models one internal boundary on aligned buffers. Count 32-byte
sectors separately per warp instruction before cache reuse. The middle,
twiddles, constants, external format conversions and spills are outside this
model. No input files or device are required.
"""

from collections import Counter


ROWS, PITCH, FIELDS, BLOCKS = 128, 16384, 11, 40
N = ROWS*PITCH
TILES = PITCH//8
PLANE = ROWS*8
ARENA = FIELDS*PLANE
EDGE = 7*ROWS


def swap_columns(c):
    difference = ((c >> 3) ^ (c >> 10)) & 3
    return c ^ (difference << 3) ^ (difference << 10)


def work(field, row, col):
    return ((col//32*FIELDS + field)*ROWS + row)*32 + col%32


def side(index):
    row, col = divmod(index, PITCH)
    return col//8*PLANE + row%32*32 + (row//32 % 2)*16 + col%8*2 + row//64


def natural(address):
    """Independent decode of a draw or parity byte position."""
    tile, local = divmod(address, PLANE)
    row = (local >> 5) | ((local & 16) << 1) | ((local & 1) << 6)
    return row*PITCH + 8*tile + ((local >> 1) & 7)


def edge(row):
    return row ^ ((row >> 5) << 2)


def transpose(width, field, prefix, residue, col):
    if width == 8:
        return field*PLANE + 64*prefix + 8*(residue ^ (prefix & 3)) + col
    # Two fields share one warp in the two-column prelude.
    return (field//2*512 + 32*prefix + 16*(field & 1)
            + 2*(residue ^ (prefix & 7)) + col)


def handoff(width, field, row, col):
    if width == 8:
        return field*PLANE + 8*(row ^ (row >> 5)) + col
    # Field parity supplies the high bank bit on a producer write.
    # The sixteen rows of a bootstrap warp supply it on a consumer read.
    return field//2*512 + 32*(row//8) + 2*((edge(row) & 15) ^ (8*(field & 1))) + col


def issue(counts, name, addresses, size, sectors, repeats=1):
    """Addresses in bytes. Include the partially active final halo warp."""
    assert all(0 <= addr and addr % size == 0 for addr in addresses)
    assert len(set(addresses)) == len(addresses)
    assert len({addr//32 for addr in addresses}) == sectors
    counts[name, size, len(addresses), sectors] += repeats


def shared(trace, accesses):
    assert len({slot % 32 for slot, _, _ in accesses}) == len(accesses)
    for slot, tag, owner in accesses:
        assert 0 <= slot < len(trace) and trace[slot] is None
        trace[slot] = tag, owner


def transform(width, forward, counts, *, mask=None, exchange=transpose, image=handoff):
    """Compare the two register decompositions at every slot of one tile.

    The full-width field offsets are multiples of both 32 banks and 32 lanes.
    Replay one representative field there and both fields per warp in the halo.
    """
    halo = width == 2
    fields = FIELDS if halo else 1
    space = 3072 if halo else PLANE
    three, four, boundary = ([None]*space for _ in range(3))
    threads = 8*width*fields
    for base in range(0, threads, 32):
        for reg in range(16):
            inner, outer, cells, addresses = [], [], [], []
            for thread in range(base, min(threads, base+32)):
                field, local = divmod(thread, 8*width)
                a, col = divmod(local, width)
                i = a + 8*(reg//8)
                digit = reg%8
                physical = digit ^ (2*(i & 3) if forward else 4*(i & 1))
                if mask is not None:
                    physical = digit ^ mask(i)
                # Decode d4 and d5 placements separately from the address.
                b = digit
                if forward:
                    if i & 2:
                        b ^= 4
                    if i & 1:
                        b ^= 2
                elif i & 1:
                    b ^= 4
                inner.append((exchange(width, field, i, physical, col),
                              (field, 8*i+b, col), thread))
                tag = field, 8*reg+a, col
                outer.append((exchange(width, field, reg, a, col), tag, thread))
                cells.append((image(width, *tag), tag, thread))
                addresses.append(4*work(field, 8*i+digit, col + (6 if halo else 0)))
            shared(three, inner)
            shared(four, outer)
            shared(boundary, cells)
            if halo:
                issue(counts, "halo image", addresses, 4, len(addresses)//2, BLOCKS)
            else:
                issue(counts, "forward" if forward else "inverse", addresses, 4,
                      4, TILES*FIELDS)
    assert [v and v[0] for v in three] == [v and v[0] for v in four]
    assert sum(v is not None for v in three) == fields*ROWS*width
    if halo:
        # Both halves of each halo transform stay within a single warp.
        # T and H occupy separate regions while the main arena is idle.
        assert all(t[1]//32 == f[1]//32 for t, f in zip(three, four) if t)
    else:
        # A warp fence suffices between the four-layer read and overwrite.
        assert all(t[1]//32 == h[1]//32 for t, h in zip(four, boundary))
    return three, boundary


def main_tile(counts, *, shuffle_width=8):
    inverse, source = transform(8, False, counts)
    forward, target = transform(8, True, counts)
    assert source == target
    # The last forward reads and next inverse writes have identical owners.
    assert all(x[1] == y[1] for x, y in zip(inverse, forward))
    carried = [None]*PLANE
    for warp in range(32):
        cells, edges, payload = [], [], []
        for lane in range(32):
            row, col = warp + 32*(lane//8), lane%8
            tag = 0, row, col
            cells.append((handoff(8, *tag), tag, lane))
            if col == 7:
                edges.append(edge(row))
            # The final lane supplies the prior tile's sent[0:6] and h.
            payload.append([(row, -1 if col == 7 else col, j) for j in range(7)])
        shared(carried, cells)
        assert len({s % 32 for s in edges}) == 4
        for lane in range(32):
            src = lane//shuffle_width*shuffle_width + (lane-1)%shuffle_width
            row = warp + 32*(lane//8)
            assert payload[src] == [(row, lane%8-1, j) for j in range(7)]
    assert [v[0] for v in source] == [v[0] for v in carried]


def bootstrap(first, halo, counts, *, rotate=True, reverse=False, negate=True):
    """The inverse uses unrotated columns. Only the edge reader changes row."""
    state = [None]*ROWS
    prior = (first-2) % PITCH
    for warp in range(8):
        draws, parity, slots, cells = [], [], [], []
        for pair in range(16):
            row = 4*warp + pair%4 + 32*(pair//4)
            source = (row - int(rotate and first == 0)) % ROWS
            indices = [source*PITCH + prior + (j ^ reverse) for j in range(2)]
            start = (row*PITCH + first-2) % N
            assert indices == [start, start+1]
            for j in range(2):
                cells.append((source, j))
            draws.append(2*side(indices[1]))
            parity.append(side(indices[0]//2))
            slot = edge(row)
            assert state[slot] is None
            slots.append(slot)
            # Project h from the two ordinary predecessors before applying the sign.
            sign = -1 if negate and indices[1] == N-1 else 1
            state[slot] = indices[0], indices[1], sign
        assert len({slot % 32 for slot in slots}) == 16
        for field in range(FIELDS):
            offsets = [handoff(2, field, r, j) for r, j in cells]
            assert len({s % 32 for s in offsets}) == 32
            assert [halo[s][0] for s in offsets] == [(field, r, j) for r, j in cells]
        issue(counts, "halo draws", draws, 2, 8)
        issue(counts, "halo old parity", parity, 2, 8)
    return state


def strip(first, stop, halo, counts, *, stale=False, **damage):
    state = bootstrap(first, halo, counts, **damage)
    for col in range(first, stop, 8):
        for row in range(ROWS):
            pos = row*PITCH + col
            slot = edge(row)
            assert state[slot] == ((pos-2) % N, (pos-1) % N, -1 if pos == 0 else 1)
            if not stale:
                state[slot] = pos+6, pos+7, 1


def global_views(counts, *, upper=1):
    # Enumerate logical indices. Every sidecar position has a unique inverse.
    for col in range(0, PITCH, 8):
        for warp in range(32):
            parity, next_bits = [], []
            for lane in range(32):
                row = warp + 32*(lane//8)
                index = row*PITCH + col + lane%8
                addr = side(index)
                assert 0 <= addr < N and natural(addr) == index
                next_bits.append(addr)
                if lane%2 == 0:
                    old = side(index//2)
                    assert natural(old) == index//2 and natural(old+upper) == index//2 + N//2
                    parity.append(old)
            issue(counts, "draws", [2*p for p in next_bits], 2, 2)
            issue(counts, "old parity", parity, 2, 2)
            issue(counts, "new parity", next_bits, 1, 1)


def columns(starts, encode, decode):
    """Factor the work address into a 32-column tile, field, row and lane."""
    assert sorted(encode(c) for c in range(PITCH)) == list(range(PITCH))
    for c in range(PITCH):
        mapped = encode(c)
        assert decode(mapped) == c
        assert mapped == encode(c & ~7) + c%8
    for first in starts[:-1]:
        prior = (first-2) % PITCH
        assert encode(prior) % 8 == 6 and encode(prior+1) == encode(prior)+1
    assert [work(f, r, 0) for f in range(FIELDS) for r in range(ROWS)] == list(
        range(0, FIELDS*ROWS*32, 32))
    assert work(FIELDS-1, ROWS-1, PITCH-1) == FIELDS*N-1


def controls(starts, halo):
    """Mutations include bijections that would pass a mere coverage check."""
    cases = {
        "missing column decode": lambda: columns(starts, swap_columns, int),
        "missing d5 swap": lambda: transform(8, True, Counter(), mask=lambda i: 2*(i & 2)),
        "wrong d4 inverse": lambda: transform(8, False, Counter(), mask=lambda i: 4*(i & 1)^4),
        "no transpose skew": lambda: transform(8, True, Counter(),
            exchange=lambda w, f, i, b, c: (8*i+b)*w+c),
        "permuted handoff": lambda: transform(8, True, Counter(),
            image=lambda w, f, r, c: handoff(w, f, r ^ 4, c)),
        "cross-row shuffle": lambda: main_tile(Counter(), shuffle_width=32),
        "missing prior row": lambda: strip(0, 8, halo, Counter(), rotate=False),
        "reversed halo": lambda: strip(8, 16, halo, Counter(), reverse=True),
        "missing sign": lambda: strip(0, 8, halo, Counter(), negate=False),
        "stale edge": lambda: strip(8, 24, halo, Counter(), stale=True),
        "same parity half": lambda: global_views(Counter(), upper=0),
    }
    for name, test in cases.items():
        try:
            test()
        except AssertionError:
            continue
        raise AssertionError(f"accepted {name}")
    print("Rejected address and carry controls", len(cases))


def main():
    starts = [8*(51*b + min(b, 8)) for b in range(BLOCKS+1)]
    assert starts[0] == 0 and starts[-1] == PITCH
    assert Counter((b-a)//8 for a, b in zip(starts, starts[1:])) == {51: 32, 52: 8}
    assert all(c % 8 == 0 for c in starts)
    columns(starts, int, int)
    columns(starts, swap_columns, swap_columns)
    counts = Counter()
    main_tile(counts)
    _, halo = transform(2, False, counts)
    for first, stop in zip(starts, starts[1:]):
        strip(first, stop, halo, counts)
    global_views(counts)
    controls(starts, halo)
    assert 2*len(halo) <= ARENA
    assert (ARENA+EDGE)*4 <= 65536
    print("Groups, halo rows, positions, shared bytes", TILES, BLOCKS*ROWS, N, 4*(ARENA+EDGE))
    print("Useful warps in main transform, carry, halo transform and bootstrap",
          2*FIELDS, 32, (FIELDS+1)//2, ROWS//16)
    print("Boundary CTA fences, grid fences, main and halo warp fences",
          4*TILES + BLOCKS, 1, 2*TILES*2*FIELDS, BLOCKS*((FIELDS+1)//2))
    # Four exchanges of each full image and two exchanges of each halo.
    # Charge final edge stores even in the last iteration of each strip.
    shared_words = 8*N*FIELDS + 4*BLOCKS*ROWS*2*FIELDS + (2*TILES+BLOCKS)*EDGE
    print("Shared lane MiB, reads and writes combined", 4*shared_words/2**20)
    print("Site, operand bytes, lanes, sectors, warp instructions, requested bytes")
    total = 0
    for (site, size, lanes, sectors), times in sorted(counts.items()):
        print(site, size, lanes, sectors, times, 32*sectors*times)
        total += 32*sectors*times
    assert total == 187*2**20 + 896*1024
    print("Boundary data requests MiB", total/2**20)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable geometry checks")
    main()
