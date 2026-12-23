"""Feasibility checks for the 256 by 8192 decomposition of the GFN square."""

from collections import Counter
from hashlib import sha256
from struct import pack

from unittest.mock import patch

from gfn_discovery_shift_order import half_field, schedule
import gfn_family_column_slots as slots


EPOCHS = 142
TILES = 128
BLOCKS = 40
FIELDS = 11
WIDTH = 2*FIELDS
TASKS = TILES*WIDTH


def plan():
    """Each triple counts inverse jobs, synchronized carries, then forward jobs."""
    # The first and last four waves each fit at most cap+22 jobs.
    cap = TASKS - (EPOCHS-8)*BLOCKS//2 - WIDTH
    assert cap == 114
    head = [(16,0,0), (40,0,0), (40,1,0)] + 7*[(18,1,22)]
    run = [(20,1,20)] + 7*[(22,1,18)] + [(0,1,40)]
    waves = head + 11*(run + [(22,0,18), (24,1,16)]) + run + [(0,1,34), (0,0,22)]
    assert len(waves) == EPOCHS
    assert sum(n+m for n, _, m in waves[:4]) == sum(n+m for n, _, m in waves[-4:]) == cap+WIDTH
    assert all(n+m == BLOCKS for n, _, m in waves[4:-4])
    return cap, waves


def job(index, action):
    # Retain the dispatch tag bit but interpret it as the strip parity.
    tile, within = divmod(index, WIDTH)
    parity, field = divmod(within, FIELDS)
    return ((tile*FIELDS+field)<<13) + (field<<4) + (parity<<3) + action


def table(waves):
    # Tile zero and the wrap tile must be inverted before the first carry.
    inverses = list(range(WIDTH)) + list(range(TASKS-WIDTH, TASKS)) + list(range(WIDTH, TASKS-WIDTH))
    inv = fwd = tile = 0
    result = []
    for n, carry, m in waves:
        jobs = [job(i, 2) for i in inverses[inv:inv+n]]
        jobs.extend(job(i, 1) for i in range(fwd, fwd+m))
        # Temporarily fill idle positions by extending the cyclic forward field list.
        # Encode the original job index in the solver's otherwise opaque offset.
        fields = [(j>>4) & 15 for j in jobs]
        fields.extend((fwd+m+j)%FIELDS for j in range(BLOCKS-n-m))
        demand = Counter(fields)
        assert min(demand[f] for f in range(FIELDS)) >= 2 and max(demand.values()) <= 5
        pending = [(i<<13) | (f<<4) | 1 for i, f in enumerate(fields)]
        with patch.object(slots, "SLOTS", BANKS):
            matched = slots.assign(pending)
        routed = []
        for b, token in enumerate(matched):
            index = token >> 13
            slot = token & slots.SELECT
            word = jobs[index] | slot if index < len(jobs) else 0
            routed.append(word | ((tile if carry and b >= 8 else 255)<<24))
        assert sorted(w & 0xfffffb for w in routed if w & 3) == sorted(jobs)
        result.append(routed)
        inv += n
        fwd += m
        tile += carry
    assert inv == fwd == TASKS and tile == TILES
    return result


BANKS = [(b%FIELDS, (b+1+b//FIELDS)%FIELDS) for b in range(BLOCKS)]


def matching_bound():
    # Hall's condition on distinct field types, including both actions.
    for subset in range(1, 1 << FIELDS):
        count = subset.bit_count()
        demand = min(5*count, BLOCKS-2*(FIELDS-count))
        covered = sum(bool(subset & ((1 << x) | (1 << y))) for x, y in BANKS)
        assert covered >= demand


def check(waves):
    packed = b"".join(pack("<152I", *row, a+16*b, *([0]*9))
                      for row, (a,b) in zip(zip(*waves, strict=True), BANKS, strict=True))
    assert len(packed) == 24320
    clean = [[w & ~slots.SELECT for w in row] for row in waves]
    carries, _ = schedule(clean)
    carried = [group[0] for group in zip(*carries, strict=True)]
    assert all(group == carried for group in carries)
    live = set()
    peaks = []
    for e, row in enumerate(waves):
        for b, w in enumerate(row):
            idx = half_field(w & ~slots.SELECT)
            if idx is None:
                assert w & 0xffffff == 0
                continue
            assert BANKS[b][(w >> 2) & 1] == idx//2 % FIELDS
            if w & 3 == 2:
                assert idx not in live
                live.add(idx)
        if e == carried[0]:
            assert all(x in live for x in range(TASKS-WIDTH, TASKS))
            assert all(half_field(w & ~slots.SELECT) not in range(TASKS-WIDTH, TASKS)
                       for w in row if w & 3 == 2)
        peaks.append(len(live))
        for w in row:
            if w & 3 == 1:
                live.remove(half_field(w & ~slots.SELECT))
    assert not live
    assert sha256(packed).hexdigest() == "59ed663d170def07240020b067d67c2f016870fca00986073b24e8e665ff5938"
    print("First, last carries, peak, cumulative, digest", carried[0], carried[-1],
          max(peaks), sum(peaks), sha256(packed).hexdigest())
    return max(peaks)


def ports():
    """Read and write covering one 512 × 32 image tile. Count each warp request."""
    for old in (True, False):
        for outer in (True, False):
            totals = Counter()
            touched = set()
            for half in range(2):
                for warp in range(16):
                    for register in range(16):
                        addresses = []
                        for lane in range(32):
                            thread = 32*warp+lane
                            if old:
                                sender = thread
                                if outer:
                                    sender = (thread & 239) | ((thread & 16)<<4) | ((thread & 256)>>4)
                                row = 32*register + sender//16
                                column = 16*half + thread%16
                            else:
                                row = 2*(16*register+warp)+half
                                column = lane
                            addresses.append(row*32+column)
                        sectors = {x//8 for x in addresses}
                        lines = {x//32 for x in addresses}
                        assert len(sectors) == 4 and len(lines) == (2 if old else 1)
                        totals["sectors"] += len(sectors)
                        totals["lines"] += len(lines)
                        touched.update(addresses)
            assert touched == set(range(16384))
            print("512" if old else "256", "outer" if outer else "inner", "column four ports",
                  {k: v*TILES*FIELDS*4 for k, v in totals.items()})

    # A lane's digit permutation is constant within each warp of 32 columns.
    for mask in (0, 4, 8, 12):
        written, read = {}, {}
        for group in range(16):
            for digit in range(16):
                for col in range(32):
                    raw = digit*512+group*32+col
                    written[raw] = (digit, group, col)
                    pos = group*512+(digit ^ mask)*32+col
                    read[pos] = (group, digit ^ mask, col)
        assert len(read) == 8192 and written == read
        assert all(line % 32 == value[2] for line, value in read.items())

    # One word per strip and field for each of two seed inputs. The adjacent
    # pair must live on the preceding strip, even across the negated wrap.
    owners = Counter()
    for r in range(512):
        for k in range(2):
            source = (32*r-2+k) % 16384
            half = (source//32) % 2
            assert source == 64*((r-1)%512//2)+32*half+30+k
            owners[half] += 1
    assert owners == {0: 512, 1: 512}


def slot(b, g, r, c):
    column = c ^ (r//2) ^ (8*(g%2)) ^ (8*b)
    return 4096*b + 256*g + 32*(r//2) + 2*column + r%2


def middle():
    # Each tag is a logical word just after the initial one-level split.
    slots = [slot(b, g, r, c) for b in range(2) for g in range(16)
             for r in range(16) for c in range(16)]
    assert sorted(slots) == list(range(8192))
    counts = Counter()
    for stride, masks in ((256, (0,)), (16, (0, 4, 8, 12)), (1, (0, 8))):
        width = 2 if stride == 16 else 1
        for mask in masks:
            touched = set()
            for warp in range(16):
                for digit in range(0, 16, width):
                    for base in range(0, 32, 32//width):
                        words = []
                        for lane in range(base, base+32//width):
                            b = lane//16 if stride == 256 else warp//8
                            for k in range(width):
                                i = digit+k
                                if stride == 256:
                                    g = i
                                    r = 2*(warp//2)+(lane//8)%2
                                    c = 8*(warp%2)+lane%8
                                elif stride == 16:
                                    g = 2*(warp%8)+lane//16
                                    r = i ^ mask
                                    c = lane%16
                                else:
                                    g = 2*(warp%8)+lane//16
                                    r = lane%16
                                    c = i ^ (mask if r & 2 else 0)
                                word = slot(b, g, r, c)
                                if stride != 256:
                                    assert word//512 == warp
                                if k:
                                    assert word == words[-1]+1
                                assert word%width == k
                                words.append(word)
                        assert len({word%32 for word in words}) == 32
                        counts[stride] += 1
                        touched.update(words)
            assert touched == set(range(8192))
    print("Shared request groups by stride", dict(counts))

    # The initial pair of strips is accessed over two directions. For either
    # row parity, a shuffle exchanges exactly half of each lane's 16 words.
    for prefix in (0, 1):
        for inverse in (False, True):
            visited = set()
            peers = Counter()
            routed = {}
            for warp in range(16):
                for h in range(2):
                    for low in range(8):
                        addresses = []
                        for lane in range(32):
                            side = lane//16
                            r = 2*(warp//2)+(lane//8)%2
                            c = 8*(warp%2)+lane%8
                            g = low+8*side
                            x = 256*g+16*r+c
                            address = (x//32)*FIELDS*16384+32*h+x%32
                            addresses.append(address)
                            visited.add(4096*h+x)
                            for b in range(2):
                                m = 8*b if inverse else 8*prefix+4*b
                                reg = g ^ m
                                # Operand h, even or odd 4096 strip, is consumed
                                # together with its mate in the same physical lane.
                                if h == 0:
                                    peer = 16*b+lane%16
                                    assert (lane ^ peer) in (0,16)
                                    key = (warp, peer, reg)
                                    assert key not in routed
                                    routed[key] = x
                                    peers[warp, lane, b != side] += 1
                        assert len({a//8 for a in addresses}) == 4
                        assert len({a//32 for a in addresses}) == 2
            assert visited == set(range(8192)) and len(routed) == 8192
            # Reconstruct the expected logical positions from the destination.
            for (warp, lane, reg), src in routed.items():
                row = 2*prefix + lane//16
                offset = 8*(row%2) if inverse else 4*(row%4)
                low_byte = (warp//2)*32 + 16*((lane//8)%2) + 8*(warp%2) + lane%8
                assert src == ((reg ^ offset)<<8) + low_byte
            assert set(routed.values()) == set(range(4096))
            assert len(peers) == 1024 and set(peers.values()) == {8}
    print("Middle ports and warp partners checked")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable layout checks")
    cap, waves = plan()
    matching_bound()
    assert check(table(waves)) == cap
    ports()
    middle()

