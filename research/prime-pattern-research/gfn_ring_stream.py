"""Offline lifetime, cache residency and critical work tests for retimed GFN columns."""

from collections import Counter

from gfn_ring_indices import FIELDS, LAST, ROWS, TILES, reject


TASKS = 2*FIELDS
COUNT = TASKS*TILES
SLOTS = 80
EPOCHS = (COUNT-1)//20+4
SECTORS = 32768  # 32-byte sectors in a MiB
SETS = 8192
IMAGE = 88*SECTORS
BANK = 6_501_248//32


def lifetime(slots=SLOTS, narrow_exit=True, delay=3, wrong_half=False):
    """Track a whole 512-row half field per address in each grid epoch."""
    inverse, forward, carry = 1022, 1039, 770
    live = {}
    loads = [Counter() for _ in range(EPOCHS)]
    for j in range(COUNT):
        t, piece = divmod(j, TASKS)
        start = piece//20 if t == LAST else j//20
        middle = t*TASKS//20+2
        finish = j//20+delay
        assert start < middle < finish < EPOCHS
        loads[start]["I"] += 1
        loads[finish]["F"] += 1
        if not piece:
            loads[middle]["C"] += 32
        if t == LAST:
            assert start < 2  # initial predecessor halo at epoch two
        source = ("held", piece) if t == LAST else ("scratch", j%slots)
        dest = ("scratch", j%slots) if narrow_exit else source
        field_slot = (t*FIELDS+piece//2)%(slots//2)
        if dest[0] == "scratch":
            assert 2*field_slot+((piece%2)^int(wrong_half)) == dest[1]
        # At an in-place carry, the read and write belong to the same task.
        # Reservations are inclusive, even on the final forward read.
        for key, begin, end in ((source, start, middle), (dest, middle, finish)):
            for epoch in range(begin, end+1):
                assert live.setdefault((epoch, key), j) == j
    total = 0
    for roles in loads:
        assert roles["I"]+roles["F"] <= 40 and roles["C"] in (0, 32)
        heaviest = forward if roles["F"] else inverse
        if roles["C"]:
            # Assign the first forward role to a carry block when present.
            heaviest += carry
        total += heaviest
    assert total == 3*inverse+141*forward+128*carry == 248125
    return total


def roots():
    """Enumerate all table addresses in the three column runs, including q."""
    first, back = {0}, set()
    for base, levels in ((1, 1), (2, 4), (32, 4)):
        for index in range(base, 2*base):
            for depth in range(levels):
                width = 1<<depth
                direct = base > 1 and depth < 2
                for group in range(width):
                    ordinary = index+(width-1+group)*base
                    mirror = (2*width+1-group)*base-1-index
                    first.add(mirror if not direct and group&2 else ordinary)
                    if direct:
                        prefix = (base-2)//5+(10 if base > 2 else 0)
                        back.add(prefix+ordinary-base)
                    else:
                        swapped = depth > 0 and group&1
                        first.add(ordinary if swapped else mirror)
    assert min(first) == 0 and max(first) < 512
    assert back == set(range(6)) | set(range(16, 112))
    return first, back


def residency(scratch_sectors):
    """One reserved streaming way per set, using the original cache stress maps."""
    first, back = roots()
    offsets = {i//4 for i in first} | {32768+i//4 for i in back}
    base = IMAGE+scratch_sectors+4*SECTORS
    assert base%SETS == IMAGE%SETS == 0
    packed = {i//4 for i in first} | {128+i//4 for i in back}
    assert len(offsets) == len(packed)
    print("First, inverse root indices and occupied sectors per field",
          len(first), len(back), len(offsets))
    maps = {
        "low": lambda x: x%SETS,
        "fold": lambda x: (x^(x>>13))%SETS,
        "mix": lambda x: ((2654435761*x)%(1<<32))>>19,
    }
    for name, bucket in maps.items():
        scratch = Counter(bucket(x) for x in range(IMAGE, IMAGE+scratch_sectors))
        assert sum(scratch.values()) == scratch_sectors
        print(name, "scratch lines per set", sorted(Counter(scratch.values()).items()))
        for layout, pitch, roots_used in (("ordinary", BANK, offsets), ("packed", 160, packed)):
            table = Counter(bucket(base+field*pitch+line)
                            for field in range(FIELDS) for line in roots_used)
            total = table+scratch
            excess = [sum(max(n-ways+1, 0) for n in total.values()) for ways in (16, 12)]
            print(name, layout, "maximum, excess over 15 and 11", max(total.values()), *excess)
            if layout == "packed" and name != "mix":
                assert max(total.values()) == scratch_sectors//SETS+1 <= 15
    return FIELDS*len(offsets)


def sensitivity(critical, scratch_sectors, column_sectors):
    # One fill/writeback per wide input/output plus one extra held round trip.
    # Charge all halo requests as misses, and drain all scratch addresses.
    halo = ROWS*(FIELDS+1)
    total = (4*IMAGE+4*SECTORS+2*TASKS*2*ROWS+halo+scratch_sectors+column_sectors)/SECTORS
    control_floor = (4*IMAGE+4*SECTORS+3*TASKS*2*ROWS)/SECTORS
    print("Streaming MiB upper, three-slot floor, incremental bandwidth us",
          total, control_floor, (total-control_floor)*3.2768)
    for control in (263203, 264245, 269033):
        work = 4999.562*40*512*(control-critical)/8033501696
        for sync in (1.415535, 1.498264):
            delta = work-14*sync-(total-control_floor)*3.2768
            print("Old load, barrier us, work saving us, net us, spare us per epoch",
                  control, sync, round(work, 6), round(delta, 6),
                  round((delta-43.36)/EPOCHS, 6))
            assert delta > 43.36


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable validation")
    lifetime(narrow_exit=False)
    reject(lifetime, slots=78)
    reject(lifetime, wrong_half=True)
    reject(lifetime, delay=2)
    for slots in (SLOTS, 4*TASKS):
        load = lifetime(slots)
        print("Slots, tasks, epochs, critical work, rejected mutations", slots, COUNT, EPOCHS, load, 3)
        scratch = slots*ROWS*2
        sensitivity(load, scratch, residency(scratch))
