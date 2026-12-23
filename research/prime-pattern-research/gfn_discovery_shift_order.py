"""Audit the emitted 142-epoch table using physical addresses and barrier ownership."""

from collections import Counter
from hashlib import sha256
from itertools import pairwise
from re import findall
from struct import pack

from gfn_discovery_direct_kernel import RING, dispatch
from gfn_discovery_shift_slice import LAYOUT, sources


FIELDS, ROWS, TILES = 11, 512, 128
PLANE = ROWS*32
HALVES = FIELDS*2
COUNT = TILES*HALVES


def words(initializer, count=142):
    """Read the block rows and hash their complete 152-word physical stride."""
    blocks = [list(map(int, row.split(","))) for row in findall(r"\{([^{}]+)\}", initializer)]
    assert 0 < count <= 152 and len(blocks) == 40 and all(len(row) == count for row in blocks)
    data = b"".join(pack("<152I", *row, *([0]*(152-count))) for row in blocks)
    assert len(data) == 24_320
    print("Padded little-endian SHA256", sha256(data).hexdigest())
    return [list(row) for row in zip(*blocks, strict=True)]


def half_field(word):
    """Resolve the root bank independently from the physical word offset."""
    assert 0 <= word < 1 << 32 and not word & 0x001f04, "reserved bits"
    action = word & 3
    if not action:
        assert not word & 0xffffff, "idle offset"
        return None
    assert action in (1, 2), "invalid action"
    offset = (word & 0x00ffe008)*2
    plane, start = divmod(offset, PLANE)
    assert offset+(ROWS-1)*32+15 < TILES*FIELDS*PLANE, "plane bound"
    assert start in (0, 16) and plane%FIELDS == (word>>4)&15, "wrong root"
    return 2*plane+start//16


def schedule(epochs):
    # A lower task owns one half-field in every row. Each upper task owns all
    # half-fields in its tile but only the 16 rows of its permanent group.
    inverse, forward = {}, {}
    carries = [[] for _ in range(32)]
    for epoch, row in enumerate(epochs):
        for block, word in enumerate(row):
            index = half_field(word)
            if index is not None:
                jobs = forward if word&3 == 1 else inverse
                assert index not in jobs, "duplicate column"
                jobs[index] = epoch
            tile = word>>24
            if tile != 255:
                assert block >= 8 and tile < TILES, "carry group"
                group = carries[block-8]
                assert tile == len(group), "carry sequence"
                group.append(epoch)
    assert len(inverse) == len(forward) == COUNT, "missing column"
    assert all(len(group) == TILES for group in carries), "missing carry"

    # The strict inequalities cover every order of execution within an epoch.
    # A 16-row, 16-column region contains exactly 256 distinct physical words.
    gaps = Counter()
    for tile, times in enumerate(zip(*carries, strict=True)):
        indices = range(tile*HALVES, (tile+1)*HALVES)
        left = max(inverse[i] for i in indices)
        right = min(forward[i] for i in indices)
        assert left < min(times), "late inverse"
        assert max(times) < right, "early forward"
        gaps[min(times)-left, right-max(times)] += 1
    # The two seed lanes for row r use the preceding row. At a group boundary
    # the producer belongs to a different block, including row zero's wrap.
    for row in range(ROWS):
        bootstrap = carries[row//16][0]
        overwritten = carries[((row-1)%ROWS)//16][-1]
        for field in range(FIELDS):
            last = (TILES-1)*FIELDS+field
            assert inverse[2*last+1] < bootstrap < overwritten, "bootstrap dependency"
    return carries, gaps


def rejected(func, expected):
    try:
        func()
    except AssertionError as error:
        if str(error) == expected:
            return
        raise
    raise AssertionError("accepted mutation: "+expected)


def controls(epochs):
    results = Counter()

    def move(epoch, slot, dest, reason):
        bad = [row.copy() for row in epochs]
        free = next(i for i, word in enumerate(bad[dest]) if not word&3)
        bad[dest][free] |= bad[epoch][slot]&0xffffff
        bad[epoch][slot] &= 0xff000000
        rejected(lambda: schedule(bad), reason)
        results[reason] += 1

    # Moving an odd half of tile 127 leaves every regular I/C/F triplet legal.
    # One case races the initializer, the other would feed it a stale word.
    for slot, word in enumerate(epochs[0]):
        index = half_field(word)
        if index is None:
            continue
        if index < HALVES:
            move(0, slot, 1, "late inverse")
        else:
            assert index//HALVES == TILES-1 and index%2
            move(0, slot, 1, "bootstrap dependency")
            move(0, slot, 139, "bootstrap dependency")
    for slot, word in enumerate(epochs[-1]):
        if word&3:
            move(141, slot, 140, "early forward")
    for block, epoch, bit, reason in (
            (0, 0, 4, "wrong root"), (0, 0, 3, "duplicate column"),
            (0, 0, 2, "reserved bits"), (0, 0, 0, "invalid action"),
            (0, 1, 31, "carry group"), (8, 1, 24, "carry sequence")):
        bad = [row.copy() for row in epochs]
        bad[epoch][block] ^= 1<<bit
        rejected(lambda: schedule(bad), reason)
        results[reason] += 1
    assert results["bootstrap dependency"] == 22
    print("Rejected packed-table changes", sum(results.values()), dict(results))


def seeds(distance=2):
    seen = set()
    for row in range(ROWS):
        for lane in (0, 1):
            local = (32*row-distance+lane)&(PLANE-1)
            prior, col = divmod(local, 32)
            logical = prior*4096+(TILES-1)*32+col
            assert logical == (row*4096-2+lane)%(ROWS*4096), "seed address"
            assert col in (30, 31) and logical not in seen
            seen.add(logical)
    # Warp 0 publishes 16 records to each upper block. Every other warp
    # requires its seed from the named 512-thread barrier.
    assert len(seen) == 2*ROWS
    return len(seen)*FIELDS


def transfer(epochs, use_epoch=False):
    """Track a representative warp's 33 shared records and lane 31's saved h."""
    shared = [None]*33
    shared[0] = edge = -1
    for tile, epoch in enumerate(epochs):
        flip = (epoch if use_epoch else tile)&1
        previous = edge
        for col in range(32):
            base = col^(31*flip)
            shared[base+1-flip] = 32*tile+col
        for col in range(32):
            base = col^(31*flip)
            h = previous if col == 0 else 32*tile+col-1
            assert shared[base+flip] == h == 32*tile+col-1, "lost predecessor"
        edge = 32*tile+31


def column_ownership():
    # Compare both wings of an in-place column, including the half of each
    # row left untouched. The second half is the same set translated by 16.
    outside, inside = {}, {}
    for lane in range(512):
        outer = lane ^ ((((lane>>4)^(lane>>8))&1)*272)
        for i in range(16):
            offset = 1024*i+lane%16
            outside[offset+32*(outer//16)] = lane//32
            inside[offset+32*(lane//16)] = lane//32
    assert len(inside) == PLANE//2 and inside.keys() == outside.keys()
    assert set(inside) | {i+16 for i in inside} == set(range(PLANE))
    cross = sum(outside[i] != owner for i, owner in inside.items())
    assert cross == 4096
    return cross


def middle_slot(stride, lane, index):
    if stride == 256:
        lane ^= (((lane>>3)^(lane>>5))&1)*40
    logical = (16*(lane//stride)+index)*stride+lane%stride
    rotated = (logical&3840) | ((logical&15)<<4) | ((logical&240)>>4)
    return rotated ^ ((rotated>>3)&12) ^ ((rotated>>4)&16)


def middle_owners(stride, mask):
    owners = [-1]*4096
    for lane in range(256):
        base = middle_slot(stride, lane, mask(lane))
        for i in range(16):
            if stride == 16:
                # One shared 4-word vector transaction.
                assert base%4 == 0
                address = (base^(i&12))+i%4
            else:
                address = base^middle_slot(stride, 0, i)
            assert owners[address] == -1
            owners[address] = lane
    assert min(owners) >= 0
    return owners


def middle(outer_warp_only=False, overwrite=False):
    # row*16 and row*256 vanish in the low mask bits for every physical row.
    def zero(lane):
        return 0

    steps = ((256, 16, zero, lambda lane: 4*((lane//16)&3)),
             (16, 1, zero, lambda lane: 4*(lane&2)),
             (1, 16, zero, zero),
             (16, 256, lambda lane: 8*((lane//16)&1), zero))
    previous = None
    contacts = []
    for start, end, send_mask, receive_mask in steps:
        send = middle_owners(start, send_mask)
        receive = middle_owners(end, receive_mask)
        if previous is not None:
            # There is no barrier after a load before the next store.
            if overwrite:
                send = [lane^32 for lane in send]
            assert previous == send, "shared overwrite"
        cross = sum(x//32 != y//32 for x, y in zip(send, receive, strict=True))
        peer = sum(x != y for x, y in zip(send, receive, strict=True))
        if outer_warp_only or 1 in (start, end):
            assert not cross, "warp-only crossing"
        assert peer > 0
        contacts.append((peer, cross))
        previous = receive
    return contacts


def study():
    low, high = sources("low"), sources("high")
    for filename in (dispatch.HEADER, dispatch.TABLE, RING, LAYOUT):
        assert low[filename] == high[filename], filename
    code, ring, layout = low[dispatch.HEADER], low[RING], low[LAYOUT]
    assert "if (epoch) grid.sync();" in code and "epochs = 142;" in code
    assert "storage[0].column" in code and "Storage& a = storage[1]" in code
    assert "barrier.sync 1, 512;" in code and "barrier.sync 2, 512;" in ring
    assert code.index("column_phase<true") < code.index("barrier.sync 1") < code.index("column_phase<false")
    assert ring.index("direct::project") < ring.index("if (!row)") < ring.index("put(state,33")
    assert "x.sent[j] = S(0u-U(x.sent[j]));" in ring and "h = S(0u-U(h));" in ring
    assert ring.index("state.seed[lane/2] = h") < ring.index("barrier.sync 2") < ring.index("edge = initial_edge")
    assert "const int flip = t&1;" in ring and "__syncwarp(0xffffffffu);" in ring
    assert ring.index("put(state,base+1-flip") < ring.index("__syncwarp") < ring.index("state.first[base+flip]")
    assert "if constexpr (From==1 || To==1) __syncwarp(0xffffffffu);" in layout
    assert "else __syncthreads();" in layout
    assert layout.count("input_pitch = 32;") == layout.count("output_pitch = 32;") == 1
    epochs = words(low[dispatch.TABLE])
    groups, gaps = schedule(epochs)
    assert all(row == groups[0] for row in groups)
    transfer(groups[0])
    print("Epochs, columns, carries, 256-word regions, seed reads",
          len(epochs), 2*COUNT, TILES*len(groups), COUNT*len(groups), seeds())
    print("Smallest I/C and C/F gaps by tile", dict(gaps))
    print("Column cross-warp contacts per job", column_ownership())
    print("Middle cross-lane and cross-warp contacts", middle())
    controls(epochs)
    rejected(lambda: seeds(1), "seed address")
    rejected(lambda: transfer(groups[0], True), "lost predecessor")
    rejected(lambda: middle(outer_warp_only=True), "warp-only crossing")
    rejected(lambda: middle(overwrite=True), "shared overwrite")
    print("Rejected 4 additional address and ordering controls")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all ordering assertions")
    study()
