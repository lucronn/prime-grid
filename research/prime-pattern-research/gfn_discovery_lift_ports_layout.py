"""Check compact q column dispatch, quartet memory layouts and price sensitivities."""

from collections import Counter, deque
from fractions import Fraction as F

import numpy as np

from gfn_discovery_lift_alarm_price import (
    DELETED, EXTERIOR, LANES, PACKED, POOLED_MS, REQUEST_MIB, STEADY, check_fee, folded,
)
from gfn_discovery_lift_quarters import TARGETS
from gfn_discovery_quarter_mask import N, first
from gfn_discovery_shift_order import half_field, schedule, words
from gfn_family_column_slots import SLOTS, assign, audit_epoch, parity


FORWARD, INVERSE = 1, 2
COST = (0, 591, 641)
TILES = 128
BLOCKS = 40


def baseline():
    epochs = []
    for original in words(parity.kernel.table()):
        epochs.append(audit_epoch(original, assign(original)))
    carries, gaps = schedule(epochs)
    assert all(group == carries[0] for group in carries) and gaps == {(1, 1): 128}
    result = []
    for epoch in epochs:
        tile = epoch[8] >> 24
        row = [None]*BLOCKS
        for b, word in enumerate(epoch):
            index = half_field(word)
            if index is not None:
                plane, half = divmod(index, 2)
                t, field = divmod(plane, 11)
                assert field in SLOTS[b]
                row[b] = (word & 3, (field, t, half))
        result.append((tile if tile < 255 else None, row))
    return result


def compress(trace, q):
    """Merge four ordinary half-columns in two consecutive tiles at the same bank."""
    compact = [(t, row.copy()) for t, row in trace]
    groups = {}
    for epoch, (_, row) in enumerate(compact):
        for block, job in enumerate(row):
            if job and job[1][0] == q:
                direction, (_, t, _) = job
                groups.setdefault((direction, t & ~1), []).append((epoch, block))
                row[block] = None
    for (direction, t), positions in groups.items():
        assert len(positions) == 4
        epoch, block = (min if direction == INVERSE else max)(positions)
        compact[epoch][1][block] = (direction, (q, t, -1))
    return compact


def banks(b):
    """Fields 0 to 9 are complete. Compact q is relabeled 10 for the new schedule."""
    primary = b % 10
    spare = (10, 0, 1, primary)[b//10]
    return {primary, spare}


def place(jobs):
    row = [None]*BLOCKS

    def put(job, seen):
        for b in range(BLOCKS):
            if b in seen or job[1][0] not in banks(b):
                continue
            seen.add(b)
            if row[b] is None or put(row[b], seen):
                row[b] = job
                return True
        return False

    for job in jobs:
        assert put(job, set())
    return row


def queue(reserve):
    """Keep up to reserve ready forwards in the queue until the final epoch."""
    pending = deque((f, 127, 1) for f in range(10))
    pending.append((10, 126, -1))
    for tile in range(TILES):
        if tile % 2 == 0 and tile < 126:
            pending.append((10, tile, -1))
        for half in range(1 if tile == 127 else 2):
            pending.extend((f, tile, half) for f in range(10))
    forward = deque()
    trace = []
    tile = 0
    for epoch in range(132):
        active = epoch not in (0, 44, 88, 131)
        jobs = []
        limit = 0 if epoch == 131 else reserve
        while len(forward) > limit:
            jobs.append((FORWARD, forward.popleft()))
        assert len(jobs) <= BLOCKS
        while pending and len(jobs) < BLOCKS:
            jobs.append((INVERSE, pending.popleft()))
        trace.append((tile if active else None, place(jobs)))
        if active:
            for half in (0, 1):
                forward.extend((f, tile, half) for f in range(10))
            if tile % 2:
                forward.append((10, tile-1, -1))
            tile += 1
    assert not pending and not forward and tile == TILES
    return trace


def verify(trace, q, slots):
    """Expand compact packets to physical tile contacts before checking all dependencies."""
    contacts = {}
    carries = []
    jobs = Counter()
    for epoch, (tile, row) in enumerate(trace):
        if tile is not None:
            assert tile == len(carries)
            carries.append(epoch)
        for b, job in enumerate(row):
            if job is None:
                continue
            direction, (field, first_tile, half) = job
            assert field in slots(b), "slot"
            jobs[direction] += 1
            if field == q:
                assert half == -1 and first_tile % 2 == 0
                pairs = [(t, h) for t in (first_tile, first_tile+1) for h in (0, 1)]
                assert len(pairs)*128*16 == 8192
            else:
                assert half in (0, 1) and 512*16 == 8192
                pairs = [(first_tile, half)]
            for t, h in pairs:
                key = (direction, field, t, h)
                assert key not in contacts and t < TILES
                contacts[key] = epoch
    assert jobs == {INVERSE: 2624, FORWARD: 2624}
    assert len(contacts) == 5632 and len(carries) == TILES
    for f in range(11):
        assert contacts[INVERSE, f, 127, 1] < carries[0] < carries[-1]
        for tile, middle in enumerate(carries):
            for half in (0, 1):
                left = contacts[INVERSE, f, tile, half]
                right = contacts[FORWARD, f, tile, half]
                assert left < middle < right, "dependency"
    return jobs.total()


def costs(trace, free=None, increment=0):
    """Ordinary role visits only. Omit loops, polling, seed work and idle costs."""
    aggregate = peak = 0
    for tile, row in trace:
        load = []
        for block, job in enumerate(row):
            lower = COST[job[0]] if job and job[1][0] != free else 0
            upper = 409+increment if tile is not None and block >= 8 else 0
            load.append(lower+upper)
        aggregate += 16*sum(load)
        peak += 16*BLOCKS*max(load)
    return aggregate, peak


def retime(trace):
    """Place contacts next to the carry at fixed field, direction, block and epoch costs."""
    result = [(tile, [None]*BLOCKS) for tile, row in trace]
    when = [epoch for epoch, (tile, _) in enumerate(trace) if tile is not None]
    groups = {}
    for epoch, (_, row) in enumerate(trace):
        for block, job in enumerate(row):
            if job is None:
                continue
            direction, (field, tile, half) = job
            if direction == FORWARD:
                ideal = when[tile+(half == -1)]+1
            elif (tile, half) in ((127, 1), (126, -1)):
                ideal = 0
            else:
                ideal = when[tile]-1
            positions, jobs = groups.setdefault((field, direction), ({}, []))
            positions.setdefault(epoch, []).append(block)
            jobs.append((ideal, job))

    for positions, jobs in groups.values():
        later = []
        for ideal, job in sorted(jobs):
            if positions.get(ideal):
                result[ideal][1][positions[ideal].pop()] = job
            else:
                later.append(job)
        spare = sorted((epoch, b) for epoch, blocks in positions.items() for b in blocks)
        for (epoch, b), job in zip(spare, later, strict=True):
            result[epoch][1][b] = job
    return result


def locality(trace, compact):
    """Inclusive LRU footprint, half-tile slices measured in KiB."""
    def size(packet):
        return 8 if packet[0] == compact else 32

    bounds = {INVERSE: {}, FORWARD: {}}
    carries = {}
    footprints = []
    auxiliary = []
    for epoch, (tile, row) in enumerate(trace):
        live = set()
        extra = 0
        for job in row:
            if job is None:
                continue
            direction, (field, t, half) = job
            if half == -1:
                pieces = [(field, u, h) for u in (t, t+1) for h in (0, 1)]
            else:
                pieces = [(field, t, half)]
            for packet in pieces:
                bounds[direction][packet] = epoch
                live.add(packet)
        if tile is not None:
            for f in range(11):
                for h in (0, 1):
                    packet = (f, tile, h)
                    carries[packet] = epoch
                    live.add(packet)
            extra = 5*32*512//1024
            if tile == 0:
                live.update((f, 127, 1) for f in range(11))
                extra += 3*32*512//1024
        footprints.append(live)
        auxiliary.append(extra)

    weights = Counter()
    for before, after in ((bounds[INVERSE], carries), (carries, bounds[FORWARD])):
        assert before.keys() == after.keys()
        for packet, start in before.items():
            end = after[packet]
            assert start < end
            region = set().union(*footprints[start:end+1])
            footprint = sum(map(size, region))
            weights[footprint, sum(auxiliary[start:end+1])] += size(packet)
    assert sum(weights.values()) == (176 if compact is None else 164)*1024
    return [sum(weight for (work, aux), weight in weights.items()
                if work+flag*aux <= cap)/1024 for flag in (0, 1) for cap in (3072, 3584, 4096)]


def dispatch():
    old = baseline()
    base, top = costs(old)
    print("Original role visits and peak", base, top)
    plan = first()
    for q, _ in TARGETS:
        field = 5+plan.fixed.index(q)
        compact = compress(old, field)
        verify(compact, field, SLOTS.__getitem__)
        total, maximum = costs(compact)
        assert base-total == EXTERIOR*LANES
        print("Field, kept epochs, aggregate and peak credit, peak credit if field free",
              field, len(compact), base-total, top-maximum, top-costs(old, field)[1])
    fast = queue(19)
    count = verify(fast, 10, banks)
    assert (count+BLOCKS-1)//BLOCKS == len(fast) == 132
    total, maximum = costs(fast)
    assert base-total == EXTERIOR*LANES
    print("New epochs, jobs, idle, banks, aggregate and peak credit", len(fast), count,
          len(fast)*BLOCKS-count, sum(len(banks(b)) for b in range(BLOCKS)), base-total, top-maximum)
    for damaged, slots, reason in ((queue(0), banks, "dependency"),
                                   (fast, lambda b: {b % 10}, "slot")):
        try:
            verify(damaged, 10, slots)
        except AssertionError as error:
            assert str(error) == reason
        else:
            raise AssertionError("Damaged compact schedule passed")
    print("Rejected missing bank and zero reserve")

    nearby = retime(fast)
    assert verify(nearby, 10, banks) == count and costs(nearby) == costs(fast)
    changes = 0
    used = set()
    for (_, old_row), (_, new_row) in zip(fast, nearby, strict=True):
        for b, (prior, current) in enumerate(zip(old_row, new_row, strict=True)):
            assert (prior is None) == (current is None)
            if current is not None:
                assert prior[0] == current[0] and prior[1][0] == current[1][0]
                changes += prior != current
                used.add((b, current[1][0]))
    print("Reassigned, banks used", changes, len(used))
    assert costs(nearby, increment=1) == (total+LANES, maximum+5*LANES//4)
    control = locality(old, None)
    assert control == [161.90625, 164.78125, 169.40625, 161.40625, 164.53125, 169.28125]
    print("Inclusive MiB work and auxiliary at 3, 3.5 and 4 MiB")
    print("Original", control)
    print("Queue", locality(fast, 10))
    print("Near carry", locality(nearby, 10))
    return F(top-maximum, LANES)

def byte_address(index):
    """Put each half-image pair at adjacent even and odd byte offsets."""
    quarter, local = np.divmod(index, N//4)
    return (local//8)*32+(quarter % 2)*16+(local % 8)*2+quarter//2


def sectors(address):
    """One aligned global instruction per row of active lanes."""
    sector = np.sort(address//32, axis=1)
    return len(sector)+int(np.count_nonzero(np.diff(sector, axis=1)))


def shared_rows():
    """Check simultaneous record starts modulo 128 bytes for each upper warp."""
    counts = Counter()
    for warp in range(16):
        for flip in (0, 1):
            for write in (0, 1):
                starts = []
                simple = []
                for lane in range(32):
                    i, quarter = warp//4, lane//8
                    slot = i+4*(quarter//2)+8*(quarter % 2)
                    col = 8*(warp % 4)+lane % 8
                    pos = (col ^ (31*flip))+(flip ^ write)
                    starts.append(33*slot+pos)
                    simple.append(33*(4*i+quarter)+pos)
                for words in (4, 2):
                    count = 32//words
                    for k in range(0, 32, count):
                        assert len({v % count for v in starts[k:k+count]}) == count
                        if words == 2:
                            assert len({v % count for v in simple[k:k+count]}) == 9
                        counts[words] += 1
    print("Shared service groups of four and two words", counts[4], counts[2])


def layout():
    # A warp spans four rows spaced by a quarter image, eight columns each.
    group, warp, lane = np.indices((32, 16, 32), dtype=np.int32)
    row = group % 8+32*(group//8)+8*(warp//4)+128*(lane//8)
    col = 8*(warp % 4)+lane % 8
    assert np.array_equal(np.sort((row*32+col).ravel()), np.arange(16384))
    here = row*4096+col
    quartet = here.reshape(-1, 4, 8)
    assert np.all(np.diff(quartet, axis=1) == N//4)
    assert np.all((here % 1024) == col)
    owners = np.empty((512, 32), dtype=np.int32)
    owners[row, col] = 16*group+warp
    crossing = np.flatnonzero(np.any(owners[:, 1:] != owners[:, :-1], axis=0))+1
    assert crossing.tolist() == [8, 16, 24]
    starts = row[:, ::4, ::8]*4096
    assert np.array_equal(np.sort(starts.ravel()), np.arange(512)*4096)
    previous = (starts-1) % N
    assert np.all(previous % 4096 == 4095)
    assert np.all((starts-2) % N == previous-1)
    assert np.unique(previous % (N//4)).size == 128
    assert np.count_nonzero(starts == 0) == 1

    requests = Counter()
    seen = np.zeros(N, dtype=bool)
    for tile in range(TILES):
        physical = (here+tile*32).reshape(-1, 32)
        ordinary = np.sort(physical.ravel()).reshape(-1, 32)
        compact = physical % (N//4)
        assert sectors(4*compact) == sectors(4*compact[:, :8]) == len(physical)
        for name, data in (("row", ordinary), ("strips", physical)):
            half = data[:, ::2]//2
            requests[name, "draw"] += sectors(data*2)
            requests[name, "read"] += sectors(half)+sectors(half+N//2)
            requests[name, "write"] += sectors(data)
        packed = byte_address(physical)
        assert np.all(np.sort(packed, axis=1) % 32 == np.arange(32))
        inverse = (2*(packed % 2)+(packed//16) % 2)*(N//4)+8*(packed//32)+(packed//2) % 8
        assert np.array_equal(inverse, physical)
        seen[packed] = True
        pair = physical[:, ::2]//2
        aligned = byte_address(pair)
        assert np.all(aligned % 2 == 0)
        assert np.array_equal(aligned+1, byte_address(pair+N//2))
        requests["paired", "draw"] += sectors(packed*2)
        requests["paired", "read"] += sectors(aligned)
        requests["paired", "write"] += sectors(packed)
    assert seen.all()
    for name in ("row", "strips", "paired"):
        mib = [requests[name, op]*32/2**20 for op in ("draw", "read", "write")]
        print(name, "regular draw, parity read and write MiB", *mib)
        assert mib == ([8, 16, 8] if name == "strips" else [4, 4, 2])
    print("Cross-warp positions per dependency", len(crossing)*512*TILES)


def price(peak):
    # Eight contacts including the two external carry passes. Middle root reads
    # are the B warp-sector count. The compact field receives proportional cost.
    roots = F(45056*42*32, 11*2**20)
    before = 8*(4*N//2**20)+roots
    assert before == F("69.25")
    unit = POOLED_MS*10**6*LANES/STEADY
    for partials in (2, 4):
        extra = folded(2048)+F(3, 32)*(partials//2-1)
        margin = DELETED-check_fee()/unit-PACKED-extra
        difference = before/4+REQUEST_MIB+partials-before
        # 31 correction operations, two feedback contacts, and the two local folds.
        carry = 31+2+F(3, 2)
        headroom = margin-EXTERIOR+peak-carry/4
        print("Partials, increased request MiB, aggregate and peak room, aggregate microseconds",
              partials, float(difference), round(float(margin), 6),
              round(float(headroom), 6), round(float(unit*margin/1000), 6))
        assert margin < 8 and headroom < 4*F(5, 4)
        print("Peak after four shuffles, aggregate after eight new operations",
              round(float(headroom-5), 6), round(float(margin-8), 6))
    print("Two fold streams retained over 32 tiles, current shared slack",
          2*32*32*8, 65536-54240)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable dispatch checks")
    peak = dispatch()
    shared_rows()
    layout()
    price(peak)
