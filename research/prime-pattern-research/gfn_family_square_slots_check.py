"""Verify packed schedules, dependencies and copy bounds against the original cubin.

Pass the compiled/ folder from gfn_family_square_link.py. Only generate()
comes from the scheduler under test. The charge model is the free splice of
the archived ordinary and indexed paths, independently of device execution.
"""

from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import combinations
from json import loads
from pathlib import Path
from sys import argv

from gfn_family_square_slots import generate


BLOCKS = 40
ROUNDS = 142
STRIDE = 608
FIELDS = 11
TILES = 128
GROUPS = 32
PLANE = 16384
ALL_HALVES = (1 << (2*FIELDS))-1
ALL_GROUPS = (1 << GROUPS)-1
FINAL_HIGH = sum(1 << (2*f+1) for f in range(FIELDS))
# Inverse of the proposed relabeling. The old trajectories 2,3,4 are
# assigned to physical fields 0,1,2. The carry never changes field order.
ORIGIN = (2, 3, 4, 0, 1, 5, 6, 7, 8, 9, 10)


# Counts per warp from the archived resident paths, in order of visits,
# encoded spacing and wait sites. Cross-check with the native pricing run.
ORDINARY = {"idleI": (18, 62, 1), "F": (591, 1122, 47), "I": (641, 1189, 45)}
INDEXED = {
    "low_index": {
        "idleI": (18, 62, 1), "F": (603, 1171, 44), "I": (643, 1218, 45),
        "idleC": (10, 41, 1), "C": (367, 815, 21),
        "seed": (584, 1366, 34), "skip": (378, 865, 22),
    },
    "high_index": {
        "idleI": (18, 62, 1), "F": (603, 1172, 45), "I": (643, 1221, 45),
        "idleC": (10, 41, 1), "C": (366, 815, 21),
        "seed": (581, 1360, 34), "skip": (377, 865, 22),
    },
}


def check_costs(label, standard, ordinary):
    """Called by the pricing replay with costs from both native bodies."""
    for key, value in INDEXED[label].items():
        assert standard[key] == value, (label, key)
    for key, value in ORDINARY.items():
        assert ordinary[key] == value, ("base", key)


@cache
def column(action, rotated):
    name = ("idleI", "F", "I")[action]
    return tuple(16*x for paths in INDEXED.values()
                 for x in (paths if rotated else ORDINARY)[name])


@cache
def carry(tile):
    if tile == 0:
        return tuple(a+15*b for paths in INDEXED.values()
                     for a,b in zip(paths["seed"], paths["skip"], strict=True))
    name = "idleC" if tile == 255 else "C"
    return tuple(16*x for paths in INDEXED.values() for x in paths[name])


def source(folder):
    text = (folder / "gfn_aligned_octet_dispatch.inc").read_text()
    rows = loads(text.replace("{", "[").replace("}", "]"))
    assert len(rows) == BLOCKS and all(len(row) == ROUNDS for row in rows)
    raw = b"".join(b"".join(w.to_bytes(4, "little") for w in row)+bytes(40)
                   for row in rows)
    assert sha256(raw).hexdigest() == "f482ed80f45dc28a4e4e2e6bb91df15533256f639ef1db8fd3bf810246c91342"
    assert sum(p.read_bytes().count(raw) for p in folder.glob("*.cubin")) == 1
    return rows


def original_jobs(rows):
    # Derive the original trajectory from the packed plane number and
    # rebuild the entire lower word without using the device address mask.
    expected = []
    peak = [0]*FIELDS
    for epoch in range(ROUNDS):
        jobs = []
        for row in rows:
            value = row[epoch] % (1 << 24)
            if not value:
                continue
            plane, bits = divmod(value, 8192)
            tile, role = divmod(plane, FIELDS)
            direction, half = bits % 4, (bits // 8) % 2
            assert direction in (1, 2) and tile < TILES
            assert bits == 16*role + 8*half + direction
            jobs.append((direction, tile, role, half))
        assert len(set(jobs)) == len(jobs)
        expected.append(set(jobs))
        for role in range(FIELDS):
            needed = sum(job[2] == role for job in jobs)
            peak[role] = max(peak[role], needed)
    return expected, peak


def unpack(raw, rows):
    assert len(raw) == BLOCKS*STRIDE
    by_epoch = [[] for _ in range(ROUNDS)]
    upper = [[] for _ in range(ROUNDS)]
    copies = Counter()
    counts = Counter()
    for b in range(BLOCKS):
        data = raw[STRIDE*b:STRIDE*(b+1)]
        tag = data[4*ROUNDS]
        assert not any(data[4*ROUNDS+1:]), "padding"
        # The 640 preload lanes are two groups of 320. A tag of 15
        # bypasses the write, so selecting such a slot must be impossible.
        banks = (tag % 16, tag // 16)
        assert banks[0] < FIELDS and banks[1] in (*range(FIELDS), 15)
        assert banks[0] != banks[1]
        used = set()
        for t in range(ROUNDS):
            entry = data[4*t:4*t+4]
            carry = entry[3]
            assert carry == rows[b][t] >> 24, "carry"
            if carry != 255:
                assert b >= 8 and carry < TILES
                upper[t].append((b-8, carry))
            low = int.from_bytes(entry[:3], "little")
            action = low & 3
            counts[action] += 1
            if not action:
                assert not low, "idle"
                continue
            assert action in (1, 2) and not (entry[1] & 31), "encoding"
            slot = (entry[0] >> 2) & 1
            # Hardware offset, in words. The two possible half-planes have
            # starts 0 and 16 in each row. Rows are separated by 32.
            address = (low & 0xffe008) << 1
            tile, inside = divmod(address, FIELDS*PLANE)
            field, column = divmod(inside, PLANE)
            assert column in (0, 16) and tile < TILES
            assert address+511*32+15 < TILES*FIELDS*PLANE
            assert entry[0] >> 4 == field, "field label"
            assert banks[slot] == field and banks[1-slot] != field, "unreachable root"
            used.add(slot)
            by_epoch[t].append((action, tile, field, column//16, carry))
        assert used == {slot for slot in (0, 1) if banks[slot] < FIELDS}, "unused copy"
        copies.update(banks[s] for s in used)
    assert counts == {0:48, 1:2816, 2:2816}
    return by_epoch, upper, copies


def replay(epochs, upper):
    # Each bit represents a physical half-plane or the 16 rows of a
    # permanent upper group. Read the state before the barrier. Delay all
    # commits until every dependency in the current round has passed.
    inverse = [0]*TILES
    carried = [0]*TILES
    forward = [0]*TILES
    cursor = [0]*GROUPS
    seeded = 0
    for jobs, carries in zip(epochs, upper, strict=True):
        pending = set()
        for action, tile, field, half, _ in jobs:
            region = (tile, field, half)
            assert region not in pending, "same-round column clash"
            pending.add(region)
            bit = 1 << (2*field+half)
            if action == 2:
                assert not inverse[tile] & bit and not carried[tile], "inverse after carry"
            else:
                assert carried[tile] == ALL_GROUPS, "early forward"
                assert not forward[tile] & bit, "duplicate forward"
        assert len({g for g,_ in carries}) == len(carries)
        for group, tile in carries:
            assert cursor[group] == tile, "carry cursor"
            assert inverse[tile] == ALL_HALVES, "missing inverse"
            assert not carried[tile] & (1 << group) and not forward[tile]
            if tile == 0:
                # The seed for row r reads columns 30 and 31 of the
                # preceding row in tile 127, including row zero's wrap.
                assert inverse[-1] & FINAL_HIGH == FINAL_HIGH, "early bootstrap"
                for r in range(16*group, 16*(group+1)):
                    for distance in (1, 2):
                        local = (32*r-distance) % PLANE
                        previous, x = divmod(local, 32)
                        assert x >= 16
                        assert previous*4096 + 127*32 + x == (4096*r-distance) % (512*4096)
                        assert not carried[-1] & (1 << (previous//16)), "stale bootstrap"
            if tile == TILES-1:
                # Every source row is used by its successor. The last
                # row of each group supplies a different group's seed.
                for reader in (group, (group+1) % GROUPS):
                    assert seeded & (1 << reader), "overwritten bootstrap"
        for action, tile, field, half, _ in jobs:
            output = inverse if action == 2 else forward
            output[tile] |= 1 << (2*field+half)
        for group, tile in carries:
            cursor[group] += 1
            carried[tile] |= 1 << group
            if tile == 0:
                seeded |= 1 << group
    assert inverse == forward == [ALL_HALVES]*TILES
    assert carried == [ALL_GROUPS]*TILES and seeded == ALL_GROUPS
    assert cursor == [TILES]*GROUPS


def shape(words):
    """Group only epochs with identical column demands and carry charges."""
    jobs = tuple(sorted((w & 3, w >> 4 & 15) for w in words))
    idle = [b for b,w in enumerate(words) if w >> 24 == 255]
    if len(idle) == BLOCKS:
        return jobs, None
    # At most two carry tiers, always with the same idle group.
    assert idle == list(range(8))
    active, = {carry(w >> 24) for w in words[8:]}
    return jobs, active


@cache
def floor(epoch, corrected):
    """The ninth most expensive column must share an active carry, if any.

    Each metric separately attains this bound or the cost of the single
    largest column plus idle carry, whichever is higher, by placing the
    eight most expensive columns on the eight idle blocks.
    """
    jobs, active = epoch
    columns = [column(a, role in corrected) for a,role in jobs]
    result = []
    for i, idle in enumerate(carry(255)):
        costs = sorted((c[i] for c in columns), reverse=True)
        peak = costs[0] + idle
        if active:
            assert active[i] > idle
            peak = max(peak, costs[8] + active[i])
        result.append(peak)
    return tuple(result)


def copy_bound(witnesses, corrected, targets, peak):
    """Minimum necessary copies from simultaneous and two-epoch demands.

    The two witness epochs have the same eight idle blocks. Every job
    exceeding any target with active carry must use an idle block. Any
    remaining idle blocks could host the role under consideration, so
    subtract all those free blocks when bounding active copies from below.
    """
    on, off = Counter(), Counter()
    for (jobs, active), target in zip(witnesses, targets, strict=True):
        demand, forced = Counter(), Counter()
        assert active is not None
        for action, role in jobs:
            assert action != 0
            demand[role] += 1
            cost = column(action, role in corrected)
            if any(a+b > t for a,b,t in zip(cost, active, target, strict=True)):
                forced[role] += 1
        free = 8 - forced.total()
        if free < 0:
            return None
        off |= forced
        for role in demand:
            on[role] = max(on[role], demand[role] - forced[role] - free)
    return [max(p, on[i]+off[i]) for i,p in enumerate(peak)]


def bounds(rows, peak):
    # A global role permutation matters only through its corrected triple.
    epochs = [shape(words) for words in zip(*rows, strict=True)]
    counts = Counter(epochs)
    assert len(counts) == 13 and counts.total() == ROUNDS
    choices = list(combinations(range(FIELDS), 3))
    target = ORIGIN[:3]
    witnesses = (epochs[10], epochs[12])
    fixed = [floor(epoch, target) for epoch in witnesses]
    relative = Counter()
    survivors = []
    totals = Counter()
    optimum = (2199998, 4372821, 149596, 2197948, 4373455, 149596)
    for corrected in choices:
        own = [floor(epoch, corrected) for epoch in witnesses]
        bound = copy_bound(witnesses, corrected, own, peak)
        relative[sum(bound)] += 1
        common = copy_bound(witnesses, corrected, fixed, peak)
        if common is not None:
            assert common == [12,10,4,4,4,4,4,4,4,10,12]
            survivors.append(corrected)
        total = [0]*6
        for epoch, count in counts.items():
            for k, cost in enumerate(floor(epoch, corrected)):
                # This comparison rules out compensation in another epoch.
                assert cost >= floor(epoch, target)[k], (corrected, k, cost)
                total[k] += count*cost
        assert (tuple(total) == optimum) == (common is not None)
        totals[tuple(total)] += 1
    assert survivors == list(combinations(range(2,9), 3))
    assert relative == {68:60, 70:70, 72:35}
    print("Two-epoch bound for the target", len(survivors), "triples, 72 copies")
    print("Two-epoch necessary copies at each triple's own floors", dict(relative))
    print("Triples, epochs, distinct demand patterns", len(choices), len(epochs), len(counts))
    for charges, number in sorted(totals.items()):
        print("Triples, ideal peak sums at low and high", number, charges[:3], charges[3:])
    return [floor(epoch, target) for epoch in epochs]


def peaks(raw, targets, balance_waits):
    """Price the actual table directly from its four-byte entries."""
    misses = Counter()
    for t, target in enumerate(targets):
        costs = []
        for b in range(BLOCKS):
            pos = STRIDE*b + 4*t
            job = column(raw[pos] & 3, raw[pos] >> 4 < 3)
            upper = carry(raw[pos+3])
            costs.append(tuple(x+y for x,y in zip(job, upper, strict=True)))
        for k, values in enumerate(zip(*costs, strict=True)):
            assert max(values) >= target[k]
            if max(values) > target[k]:
                misses[k] += 1
    assert misses == ({} if balance_waits else {2:12, 5:12})
    print("Peak misses by metric", dict(misses))


def verify(raw, rows, original, peak, balance_waits):
    epochs, upper, copies = unpack(raw, rows)
    replay(epochs, upper)
    priority = Counter()
    for actual, expected in zip(epochs, original, strict=True):
        restored = {(a,t,ORIGIN[f],h) for a,t,f,h,_ in actual}
        assert len(restored) == len(actual) and restored == expected, "changed timeline"
        ordinary_i = sum(a == 2 and f >= 3 for a,_,f,_,_ in actual)
        for a,_,field,_,carry in actual:
            if field < 3 and a == 2:
                assert carry == 255, "rotated inverse on carry"
                priority["rotated inverse"] += 1
            if ordinary_i <= 2 and (field < 3 or a == 2):
                assert carry == 255, "low-demand priority"
                priority["low-demand"] += 1
    assert priority["rotated inverse"] == 3*256
    # A block executes at most one half-field job per round. Each role
    # therefore needs its peak simultaneous demand in persistent copies.
    # A single global permutation of the roles preserves the sum of peaks.
    assert sorted(ORIGIN) == list(range(FIELDS))
    assert sum(peak) == 68
    needed = [peak[role] for role in ORIGIN]
    if balance_waits:
        needed[ORIGIN.index(0)] += 2
        needed[ORIGIN.index(10)] += 2
    assert copies == dict(enumerate(needed))
    print("Original demands", peak, "physical copies", needed)
    print("Attained bank count", copies.total(), "priority", dict(priority))
    print("Checked 5632 column jobs, 4096 carries, 11264 bootstrap addresses, 142 epochs")
    return epochs, upper


def expect_failure(check, reason):
    try:
        check()
    except AssertionError as error:
        assert str(error) == reason, (reason, str(error))
    else:
        raise AssertionError("accepted damage: " + reason)


def controls(raw, rows, epochs, upper):
    offset = next(i for i in range(0, 4*ROUNDS, 4) if raw[i] & 3)
    for i, bit, message in ((offset, 2, "unreachable root"), (offset, 4, "field label"),
                            (offset+3, 0, "carry"), (4*143, 0, "padding")):
        bad = bytearray(raw)
        bad[i] ^= 1 << bit
        expect_failure(lambda: unpack(bad,rows), message)
    # Simulate a missing inverse in the first round, independently for
    # tile 0 and tile 127. Only the latter can violate the wrap seed.
    for tile, message in ((0,"missing inverse"), (127,"early bootstrap")):
        altered = [list(batch) for batch in epochs]
        job = next(j for j in altered[0] if j[0] == 2 and j[1] == tile)
        altered[0].remove(job)
        expect_failure(lambda: replay(altered,upper), message)
    altered = [list(batch) for batch in epochs]
    job = next(j for j in altered[-1] if j[0] == 1)
    altered[-1].remove(job)
    last_carry = max(t for t,batch in enumerate(upper) if any(tile == job[1] for _,tile in batch))
    altered[last_carry].append(job)
    expect_failure(lambda: replay(altered,upper), "early forward")
    print("Rejected four image faults and three dependency faults")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    rows = source(Path(argv[1])/"base")
    original, peak = original_jobs(rows)
    targets = bounds(rows, peak)
    for balance_waits in (False, True):
        image = generate([list(col) for col in zip(*rows, strict=True)], balance_waits)
        epochs, upper = verify(image, rows, original, peak, balance_waits)
        peaks(image, targets, balance_waits)
        controls(image, rows, epochs, upper)
        print("Verified slot SHA256", sha256(image).hexdigest())
