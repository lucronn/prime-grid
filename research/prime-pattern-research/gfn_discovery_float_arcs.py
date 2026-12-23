"""Pair opposite half-tiles across two epochs and price all recoverable high-byte sectors."""

from collections import Counter, defaultdict
from contextlib import redirect_stdout
from fractions import Fraction as Q
from hashlib import sha256
import json

import numpy as np

from gfn_discovery_float_front_floor import certificate, control
from gfn_discovery_float_group import grouped
from gfn_discovery_float_pack import BLOCKS, EPOCHS, JOBS, MIB, N, ROWS, WIDTH, reject_damage, verify


SPAN = ROWS*WIDTH
HALVES = 128
FP_FIELDS = 4
ATTEMPT = "70e6f555bbf44238a5f2ab2526910f55"
REPORT = "3c6a8e020b1e1c285272b4282855f56125144047fb7fc56323f2a8dbfd1a694e"


def schedule():
    """Split each old large/small epoch pair by arc instead of field size."""
    starts, inverse, forward, peak = grouped()
    jobs = defaultdict(list)
    for direction, table in (("I", inverse), ("F", forward)):
        old = table.copy()
        for tile in range(HALVES):
            first, last = old[tile, 10], old[tile, 8]
            assert first < last
            for arc, epoch in enumerate((first, last)):
                half = tile+arc*HALVES
                for field in range(8, 12):
                    assert old[half, field] == (first if field >= 10 else last)
                    table[half, field] = epoch
                    slot = 8*(field-8)+tile%8
                    jobs[epoch].append((slot, direction, arc, tile, field-8))
        assert Counter(old.values()) == Counter(table.values())

    verify(starts, inverse, forward)
    reject_damage(starts, inverse, forward)
    assert max(sum(inverse[k] <= t <= forward[k] for k in inverse)
               for t in range(EPOCHS)) == peak == 296
    assert 2*JOBS == 6144 and (2*JOBS+BLOCKS-1)//BLOCKS == EPOCHS == 154

    waiting = {}
    durations = Counter()
    for epoch, batch in sorted(jobs.items()):
        assert sorted(slot for slot, *_ in batch) == list(range(32))
        assert len({(direction, arc) for _, direction, arc, _, _ in batch}) == 1
        for slot, direction, arc, tile, field in batch:
            if arc == 0:
                assert slot not in waiting
                waiting[slot] = epoch, direction, tile, field
            else:
                start, *identity = waiting.pop(slot)
                assert identity == [direction, tile, field]
                durations[epoch-start] += 1
    assert not waiting and durations == {1: 896, 2: 128}
    print("Schedule epochs, peak, paired slot lifetimes", EPOCHS, peak, dict(durations))
    return jobs


def traffic():
    """Each half-warp accesses one intersection of a column job and a row job."""
    # For a fixed physical row and field, dropping their common aligned offset
    # preserves all sector equalities. Middle lane l accesses tile 16*h+l//16.
    def sectors(indices, size):
        return len({i*size//32 for i in indices})

    old_high = new_high = low = 0
    for warp in range(8):
        for digit in range(8):
            lanes = range(warp*32, warp*32+32)
            loc = [(16*digit+lane//16)*FP_FIELDS*SPAN+lane%16 for lane in lanes]
            assert sectors(loc, 1) == sectors(loc, 2) == 2
            old_high += 2*sectors(loc, 1)
            new_high += sectors(loc, 2)
            low += 2*sectors(loc, 2)
    factor = 2*FP_FIELDS*ROWS*32
    assert (old_high*factor, new_high*factor, low*factor) == (32*MIB, 16*MIB, 32*MIB)
    # A column warp fetches the pair as 32 contiguous shorts in the first
    # inverse and writes them in the second forward. Other high access is shared.
    assert sectors(range(32), 2) == 2*sectors(range(32), 1) == 2
    column_bytes = 2*FP_FIELDS*N*3
    handoffs = factor*(low+new_high)+column_bytes
    assert handoffs == 2*2*FP_FIELDS*N*3 == 96*MIB
    # Four 32-bit scratch words per column thread in separate planes, one
    # write and one read for each deferred byte. This is shared, not global.
    assert SPAN == 512*4*4
    for plane in range(4):
        assert len({(plane*512+t)%32 for t in range(32)}) == 32
    cache_bytes = 2*SPAN*HALVES*FP_FIELDS*2
    assert cache_bytes == 16*MIB and 32768+13312+SPAN == 54272
    print("Middle data MiB before/after; packed handoffs; extra shared traffic",
          128+(old_high+low)*factor//MIB, 128+(new_high+low)*factor//MIB,
          handoffs//MIB, cache_bytes//MIB)


def replay(jobs):
    """Exercise destructive reuse of one high image in both directions with tagged words."""
    assert np.little_endian
    low = np.empty((2, HALVES, FP_FIELDS, SPAN), dtype=np.uint16)
    high = np.empty((HALVES, FP_FIELDS, 2, SPAN), dtype=np.int8)
    packed = high.reshape(HALVES, FP_FIELDS, SPAN, 2)
    shorts = high.view(np.uint16).reshape(HALVES, FP_FIELDS, SPAN)
    assert np.shares_memory(high, shorts) and np.shares_memory(high, packed)
    cache = np.empty((32, SPAN), dtype=np.int8)
    position = np.arange(SPAN, dtype=np.int32)

    def label(arc, tile, field):
        # The odd multiplier permutes the positive half of the 24-bit range.
        base = ((HALVES*arc+tile)*FP_FIELDS+field)*SPAN
        return ((position+base)*53+29) & 0x7fffff

    def combine(lo, hi):
        return lo.astype(np.int32)+(hi.astype(np.int32)<<16)

    for tile in range(HALVES):
        for field in range(FP_FIELDS):
            for arc in range(2):
                value = ~label(arc, tile, field)
                low[arc, tile, field] = value
                packed[tile, field, :, arc] = value>>16

    # Complement at each synthetic column transform and carry. A complete
    # load precedes any write, like the column block's transpose barrier.
    for epoch, batch in sorted(jobs.items()):
        for slot, direction, arc, tile, field in batch:
            lo = low[arc, tile, field]
            hi = high[tile, field, arc]
            pair = shorts[tile, field]
            want = label(arc, tile, field)
            if direction == "I":
                if arc == 0:
                    cache[slot] = pair>>8
                    upper = pair.astype(np.int8)
                else:
                    upper = cache[slot]
                value = ~combine(lo, upper)
                assert np.array_equal(value, want), ("inverse", epoch, slot)
                lo[:] = value
                hi[:] = value>>16
            else:
                # Carries are represented by per-cell tags, evaluated just
                # before consumption. The schedule separately checks readiness.
                assert np.array_equal(combine(lo, hi), want), ("carry", epoch, slot)
                lo[:] = ~want
                hi[:] = (~want)>>16
                value = ~combine(lo, hi)
                assert np.array_equal(value, want), ("forward", epoch, slot)
                lo[:] = value
                if arc == 0:
                    cache[slot] = value>>16
                else:
                    pair[:] = cache[slot].view(np.uint8) | ((value>>16).astype(np.uint16)<<8)

    # Decode as a middle thread, with digits h and h+8 in a single word.
    # Scan by row rather than replaying the column iterator.
    lanes = np.arange(256)
    tile = 16*np.arange(8)[:, None]+lanes//16
    for field in range(FP_FIELDS):
        for row in range(ROWS):
            offset = row*16+lanes%16
            pair = shorts[tile, field, offset]
            for arc in range(2):
                upper = (pair>>(8*arc)).astype(np.int8)
                value = combine(low[arc, tile, field, offset], upper)
                index = ((arc*HALVES+tile)*FP_FIELDS+field)*SPAN+offset
                assert np.array_equal(value, (53*index+29) % (1<<23))
    print("Tagged positions each way, signed values represented", FP_FIELDS*N, 2*FP_FIELDS*N)


def paired_boundary():
    """Prove the grouped and paired optima within the additive column model."""
    from gfn_discovery_float_front_floor import BOOT16, VECTORS, common
    from gfn_discovery_float_native import boundary, packed_epochs, prices

    vectors = dict(VECTORS, B=tuple(Q(x, 16) for x in BOOT16))

    def lines(col, carry):
        visits, fp, integer, wide = (x+y for x, y in zip(vectors[col], vectors[carry], strict=True))
        return {(Q(visits, 2), 0), (fp, 0), (integer, wide)}

    def peaks(epochs):
        base, slope = common(EPOCHS), 0
        for columns, carries in epochs:
            roles = Counter(columns)
            carry = carries[0]
            assert carries.count(carry) in (32, 40)
            # More than eight copies force at least one onto an active slot.
            # Put these roles first to give a matching feasible assignment.
            main = [c for c in columns if roles[c] > 8]
            spare = [c for c in columns if roles[c] <= 8]
            assert len(main) in (32, 40)
            forced = set().union(*(lines(c, carry) for c in set(main)))
            assigned = set(zip(main+spare, carries, strict=True))
            costs = set().union(*(lines(c, k) for c, k in assigned))
            winning = [(b, m) for b, m in forced
                       if all(b >= x and b+m >= x+y for x, y in costs)]
            assert len(winning) == 1
            (constant, increase), = winning
            base += constant
            slope += increase
        endpoints = (base, base+slope)
        for t, exact in enumerate(endpoints):
            estimate = boundary(epochs, prices(vectors, 1+t), 1)+common(EPOCHS)
            assert exact == estimate
        return endpoints

    old = packed_epochs(grouped)
    paired = []
    for columns, carries in old:
        new = list(columns)
        for role in ("SI", "LI", "SF", "LF"):
            if role in columns:
                assert columns.count(role) == 32
                other = ("L" if role[0] == "S" else "S")+role[1]
                for _ in range(16):
                    new[new.index(role)] = other
        paired.append((new, carries))
    before, after = peaks(old), peaks(paired)
    assert all(a-b == 6426 for a, b in zip(after, before, strict=True))
    print("Boundary prices at endpoints before, after", before, after)
    return after


def rates():
    """Read exact clock ticks and test a timing model favorable to the new layout."""
    from gfn_discovery_float_balance_check import BALANCE, reader
    from mersenne_guarded_replay import RACE

    path = RACE/("cuda-"+BALANCE.calibration)/ATTEMPT/"report.json"
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == REPORT
    with redirect_stdout(None):
        groups = reader.read(json.loads(raw), BALANCE)
    assert len(groups) == 12
    frontiers = paired_boundary()
    paired = []
    ratios = []
    for t in (Q(0), Q(1)):
        front, middle = control(t)
        ratios.append((front+middle-certificate(t))/middle)
        paired.append((front+middle-frontiers[int(t)])/middle)
    relaxed = max(ratios)
    assert relaxed == ratios[1]
    print("Paired T/K equality thresholds", *map(float, paired))
    for clock, name in enumerate(("event", "wall")):
        times = {a: Q(sum(g[a][clock] for g in groups), 12*32*reader.TICKS_PER_MS)
                 for a in "KSTB"}
        print(name, "T vs B saving %, wins, T vs K min loss %",
              float(100*(1-times["T"]/times["B"])),
              sum(g["T"][clock] < g["B"][clock] for g in groups),
              float(100*min(Q(g["T"][clock],g["K"][clock])-1 for g in groups)))
        for target, multiplier in (("K", Q(1)), ("floor", relaxed), ("paired", max(paired))):
            gap = times["T"]-multiplier*times["K"]
            remove = gap/times["T"]
            assert Q(1,12) < remove < Q(1,2)
            # Grant a free remap. Charge each high sector x times the other
            # data-sector price. Ignore roots, barriers and all arithmetic.
            threshold = 160*remove/(16-32*remove)
            assert 16*threshold/(160+32*threshold) == remove
            rate = Q(16*MIB, 10**6)/gap
            print(name, target, "gap us, % of T, high relative price, exposed GB/s",
                  *(float(x) for x in (1000*gap, 100*remove, threshold, rate)))
        for label, saved in (("uniform sectors", times["T"]/12),
                             ("320 GB/s", Q(16*MIB, 320*10**6))):
            ratio = (times["T"]-saved)/times["K"]
            assert ratio > relaxed
            print(name, label, "residual T/K", float(ratio))
        best_round = min(Q(11*g["T"][clock], 12*g["K"][clock]) for g in groups)
        assert best_round > relaxed
        print(name, "best single-round T/K after uniform sector credit", float(best_round))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable schedule and in-place checks")
    batches = schedule()
    traffic()
    replay(batches)
    rates()
