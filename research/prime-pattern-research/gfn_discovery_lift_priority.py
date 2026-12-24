"""Replay compact forward priority and price shared upper and lower column work."""

from collections import Counter, defaultdict
from fractions import Fraction as F

import numpy as np

from gfn_discovery_lift_alarm_price import (
    DELETED, EXTERIOR, LANES, PACKED, POOLED_MS, REQUEST_MIB, STEADY, check_fee, folded,
)
from gfn_discovery_lift_column_bound import schedule
from gfn_discovery_lift_ports_layout import (
    BLOCKS, COST, FORWARD, INVERSE, banks, baseline, costs, queue, retime, verify,
)


Q = 10
CARRY = 34
LAST = (FORWARD, (Q, 126, -1))
PART = (FORWARD, (Q, 127, -1))
REAL = {"forward": 523, "inverse": 543}
PAIRED = {"forward": 955, "inverse": 995}
UNIT = POOLED_MS*10**6*LANES/STEADY
MARGIN = DELETED-check_fee()/UNIT-PACKED-(folded(2048)+F(1, 32)-F(1, 2))


def exchange(trace, e1, b1, e2, b2):
    left, right = trace[e1][1], trace[e2][1]
    left[b1], right[b2] = right[b2], left[b1]


def copy_trace(trace):
    return [(tile, row.copy()) for tile, row in trace]


def priority(near):
    trace = copy_trace(near)
    for epoch in (18, 59, 100):
        exchange(trace, epoch, 1, epoch, 9)
    exchange(trace, 43, 1, 44, 1)
    assert verify(trace, Q, banks) == 5248 and costs(trace) == costs(near)
    used = {(b, j[1][0]) for _, row in trace for b, j in enumerate(row) if j}
    assert len(used) == 62
    wrong = copy_trace(trace)
    exchange(wrong, 18, 1, 18, 11)
    try:
        verify(wrong, Q, banks)
    except AssertionError as error:
        assert str(error) == "slot"
    else:
        raise AssertionError("Wrong bank passed")
    return trace


def split_last(trace):
    """Distribute the final compact pair over two eight-warp lower roles."""
    half = copy_trace(trace)
    assert half[131][1][:2] == [LAST, (FORWARD, (1, 124, 1))]
    assert half[130][1][21] is None
    exchange(half, 130, 21, 131, 1)
    # These two slots share epoch and bank. Rejoin them to check all old contacts.
    assert Q in banks(1) and verify(half, Q, banks) == 5248
    half[131][1][1] = PART
    lanes = [64*(i//32)+32*piece+i%32 for piece in (0, 1) for i in range(256)]
    assert sorted(lanes) == list(range(512))
    assert sum(j is not None for _, row in half for j in row) == 5249
    return half


def packets(job, split):
    direction, (field, tile, half) = job
    if field != Q:
        return [(field, tile, half)]
    tiles = [tile] if split and job in (LAST, PART) else [tile, tile+1]
    return [(field, t, h) for t in tiles for h in (0, 1)]


def locality(trace, real=None):
    """Inclusive KiB reuse distance. The q input and inverse output never alias."""
    split = trace[-1][1][1] == PART
    carry = {}
    contact = {INVERSE: {}, FORWARD: {}}
    live = []
    sizes = {}
    aux = []
    activity = Counter(epoch for epoch, _ in (real or {}).values())

    def touch(direction, packet):
        key = (direction if packet[0] == Q else 0, *packet)
        current.add(key)
        sizes[key] = 8 if key[0] == INVERSE else 32

    for epoch, (tile, row) in enumerate(trace):
        current = set()
        for job in row:
            if job is None:
                continue
            for packet in packets(job, split):
                direction = job[0]
                assert packet not in contact[direction]
                contact[direction][packet] = epoch
                touch(direction, packet)
                if packet[0] == Q and direction == FORWARD:
                    # The compact work slot is free after its inverse reaches the carry.
                    touch(INVERSE, packet)
        if tile is not None:
            for field in range(11):
                for h in (0, 1):
                    packet = (field, tile, h)
                    carry[packet] = epoch
                    touch(INVERSE, packet)
                    touch(FORWARD, packet)
                if tile == 0:
                    touch(INVERSE, (field, 127, 1))
        live.append(current)
        extra = 80*(tile is not None)+48*(tile == 0)
        # Stress: also count each carry feedback read/write and all moved real I/O.
        aux.append((extra, extra+128*(tile is not None)+32*activity[epoch]))

    weights = Counter()
    for direction in (INVERSE, FORWARD):
        assert contact[direction].keys() == carry.keys()
        for packet, middle in carry.items():
            other = contact[direction][packet]
            start, end = (other, middle) if direction == INVERSE else (middle, other)
            assert start < end
            region = set().union(*live[start:end+1])
            work = sum(sizes[key] for key in region)
            old, stress = map(sum, zip(*aux[start:end+1]))
            weight = 8 if packet[0] == Q and direction == INVERSE else 32
            weights[work, old, stress] += weight
    assert sum(weights.values()) == 170*1024
    return [sum(v for (work, old, stress), v in weights.items()
                if work+(old, stress, stress+8192)[model] <= cap)/1024
            for model in range(3) for cap in (3072, 3584, 4096)]


def visits(trace, forward=0, carry=0, inverse=0, half_extra=0):
    """Prices in warp visits, retaining distinct lower and upper roles."""
    split = trace[-1][1][1] == PART
    loads = []
    for tile, row in trace:
        current = []
        for b, job in enumerate(row):
            charge = 16*(409+CARRY+carry) if tile is not None and b >= 8 else 0
            if job:
                cost = COST[job[0]]
                if job[1][0] == Q:
                    cost += forward if job[0] == FORWARD else inverse
                if split and job in (LAST, PART):
                    charge += 8*(cost+half_extra)
                else:
                    charge += 16*cost
            current.append(charge)
        loads.append(current)
    return loads


def slack(trace):
    result = Counter()
    for (_, row), prices in zip(trace, visits(trace), strict=True):
        for b, job in enumerate(row):
            if job and job[0] == FORWARD and job[1][0] == Q:
                result[(max(prices)-prices[b])//16] += 1
    return result


def price(loads, base, real=None):
    """Replace the external paired visits only for the actual moved strips."""
    external = 0
    counts = Counter()
    billed = [row.copy() for row in loads]
    for (direction, tile, strip), (e, b) in (real or {}).items():
        billed[e][b] += 4*REAL[direction]
        counts[direction, tile] += 1
        external += 2*PAIRED[direction]
    assert all(n == 4 for n in counts.values())
    aggregate = sum(map(sum, billed))-external
    peak = BLOCKS*sum(map(max, billed))-external
    common = MARGIN-EXTERIOR+CARRY
    return common+F(base[0]-aggregate, LANES), common+F(base[1]-peak, LANES)


def shifted(jobs, trace, loads, stop, directions, rebalance):
    groups = defaultdict(list)
    moves = {}
    when = [e for e, (tile, _) in enumerate(trace) if tile is not None]
    for job, (e, b) in jobs.items():
        direction, tile, strip = job
        if tile >= stop or direction not in directions:
            continue
        assert 0 <= strip < 4 and 0 <= b < 8
        if direction == "forward":
            assert e > when[tile]
        else:
            assert e < when[tile]
            if (tile, strip) == (127, 3):
                assert e < when[0]
        groups[e].append((job, b))
        moves[job] = (e, b)
    if rebalance:
        for e, entries in groups.items():
            blocks = sorted(range(8), key=loads[e].__getitem__)
            for index, (job, _) in enumerate(sorted(entries, key=lambda x: -REAL[x[0][0]])):
                moves[job] = (e, blocks[index])
    assert len(set(moves.values())) == len(moves) == 4*stop*len(directions)
    return moves


def real_layout():
    """Use two natural halves at the carry and interleaved complex middle words."""
    cells = np.arange(256*4096, dtype=np.int32).reshape(256, 128, 4, 8)
    half = cells.size
    endpoints = np.stack([cells, half+cells])
    middle = np.stack([2*cells, 2*cells+1], axis=-1)
    for data in (endpoints, middle):
        assert np.array_equal(np.sort(data.ravel()), np.arange(2*half))
    # Each narrow strip reads eight consecutive words per component and row.
    assert np.all(endpoints[..., 0] % 8 == 0)
    assert np.all(np.diff(endpoints, axis=-1) == 1)
    assert np.all(np.diff(middle.reshape(-1, 16), axis=-1) == 1)
    # Each external pair takes two contiguous strips, in aligned pairs of columns.
    pairs = endpoints.reshape(2, 256, 128, 2, 8, 2)
    assert np.all(pairs[..., 0] % 2 == 0) and np.all(pairs[..., 1] == pairs[..., 0]+1)
    assert np.array_equal(middle.reshape(-1, 4)[:, 0], pairs[0, ..., 0].ravel()*2)
    group, warp, lane = np.indices((32, 16, 32))
    row = group % 8+32*(group//8)+8*(warp//4)+128*(lane//8)
    col = 8*(warp % 4)+lane % 8
    assert np.array_equal(np.sort((32*row+col).ravel()), np.arange(512*32))
    for tile in range(128):
        real = row*4096+tile*32+col
        assert np.array_equal(real, endpoints[row//256, row%256, tile, col//8, col%8])
    print("Mixed scalar endpoint and middle words", endpoints.size, middle.size)


def rounded(values):
    return tuple(round(float(x), 6) for x in values)


def main():
    real_layout()
    ready = queue(19)
    near = retime(ready)
    trace = priority(near)
    split = split_last(trace)
    base = costs(baseline())
    assert base[0]-costs(trace)[0] == EXTERIOR*LANES
    assert base[1]-costs(trace)[1] == F("62.59765625")*LANES
    assert slack(trace) == {493: 62, 443: 1, 0: 1}
    print("Slack before and after", slack(near), slack(trace))
    zero = price(visits(trace), base)
    assert zero == (MARGIN, MARGIN-EXTERIOR+F("62.59765625")-F(CARRY, 4))
    print("Forward, aggregate, previous, priority and split peaks")
    for add in (0, 192, 256, 320, 337, 384, 583):
        aggregate, peak = price(visits(trace, add), base)
        earlier, prior_peak = price(visits(near, add), base)
        divided, half_peak = price(visits(split, add), base)
        assert earlier == aggregate == divided == MARGIN-F(add, 64)
        if add <= 443:
            assert peak == zero[1]-F(add*40, 4096)
            assert half_peak == zero[1]
        print(add, *rounded((aggregate, prior_peak, peak, half_peak)))
    for excess in (254, 255):
        _, peak = price(visits(split, 337, half_extra=excess), base)
        assert (peak == zero[1]) == (excess == 254)
    print("Forward 337, carry, inverse, aggregate, priority and split peaks")
    for carry, inverse in ((1, 0), (1, 1), (1, 32), (2, 0), (3, 0)):
        total, peak = price(visits(trace, 337, carry, inverse), base)
        _, divided = price(visits(split, 337, carry, inverse), base)
        print(carry, inverse, *rounded((total, peak, divided)))

    jobs = schedule()
    loads = visits(split, 337, 1)
    initial = price(loads, base)
    print("Tiles, direction, aggregate, fixed and reordered peaks, extra root MiB")
    for directions in (("forward", "inverse"), ("forward",), ("inverse",)):
        for stop in (8, 16, 32, 64, 128):
            fixed = shifted(jobs, split, loads, stop, directions, False)
            moved = shifted(jobs, split, loads, stop, directions, True)
            total, peak = price(loads, base, fixed)
            reordered, balanced_peak = price(loads, base, moved)
            delta = sum(2*REAL[d]-PAIRED[d] for d in directions)*F(stop, 64*128)
            assert total == reordered == initial[0]-delta and balanced_peak >= peak
            extra = F(len(moved)*2*15*32, 2**20)
            print(stop, "+".join(directions), *rounded((total, peak, balanced_peak, extra)))

    print("Cache at 3, 3.5, 4 MiB: old aux, real stress, full backup scan")
    for name, table in (("ready", ready), ("near", near), ("priority", trace), ("split", split)):
        print(name, locality(table))
    for stop in (8, 16, 32, 64, 128):
        moved = shifted(jobs, split, loads, stop, REAL, True)
        print("With both real columns, tiles, stress", stop, locality(split, moved)[3:6])
    print("Split spare, microseconds, full replay percentage ceiling",
          *rounded((*initial, min(initial)*UNIT/1000, 100*min(initial)*LANES/STEADY)))
    # Spill one b per word and reload it to perform its weighted sum outside.
    # The store replaces a carry MAC. Charge load + MAC with even the weight free.
    outside = min(initial)-(2-F(1, 16))
    assert outside < 0
    print("Room after spilling every b, optimistic weight-free price", *rounded([outside]))
    # One weight fetch per carry word and one read for each partial, even with
    # the cross-warp reduction, addressing, and b partial stores granted for free.
    total, peak = price(visits(split, 337, 2), base)
    stresses = (total-F(3, 32), peak-F(3, 32))
    print("After b weight and both partial reads, aggregate, peak and microseconds",
          *rounded((*stresses, min(stresses)*UNIT/1000)))
    traffic = F("69.25")/4+12+REQUEST_MIB+3-F("69.25")
    assert traffic == F("31.4375")
    print("Delta MiB before lookups, plus weights and global carry constants",
          *rounded((traffic, traffic+F(1, 2)+4)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable scheduling checks")
    main()
