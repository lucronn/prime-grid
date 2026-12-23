"""Independent row-compressed fully associative LRU for retimed octet carries."""

from collections import OrderedDict
from itertools import chain


ROWS = 512
TILES = 128
WIDTH = 22
TASKS = TILES*WIDTH
HELD = TASKS-WIDTH
CAPACITIES = (224, 256, 192)  # 32-byte sectors per row at 3.5, 4, 3 MiB


def pattern(r, a):
    """Split each run symmetrically around a possible middle 20/20 step."""
    assert 4 <= r <= 10 and 2 <= a <= 22-2*r
    yield a, 0, False
    runs = (TILES+r-1)//r
    shorter, extra = divmod(TILES, runs)
    for i in range(runs):
        count = shorter+int(i < extra)
        side = (count-2)//2
        end = 18+2*count
        yield WIDTH-a, WIDTH-a, False
        yield end, a, True
        for _ in range(side):
            yield 18, 22, True
        if count % 2:
            yield 20, 20, True
        for _ in range(side):
            yield 22, 18, True
        yield a, end, True
    yield 0, WIDTH, False


def schedule(r, a):
    """Assign physical slots before releasing forwards. Hold tile 127 in place."""
    slots = 58+2*r
    stack = list(reversed(range(TASKS, TASKS+slots)))
    active = {}
    waves = []
    inverted = carried = forwarded = peak = critical = 0
    for epoch, (ni, nf, step) in enumerate(pattern(r, a)):
        inv = list(range(inverted, min(HELD, inverted+ni)))
        carry = list(range(carried, carried+step*WIDTH))
        fwd = list(range(forwarded, min(forwarded+nf, carried)))
        inverted += len(inv)
        carried += len(carry)
        forwarded += len(fwd)
        if not epoch:
            inv = list(range(HELD, TASKS))+inv
        if carry and carry[0] == 0:
            assert epoch == 2 and all(active[j] == j for j in range(HELD, TASKS))
        assert len(fwd)+len(inv) <= 40
        assert all(j in active for j in carry+fwd)
        for j in inv:
            assert j not in active
            active[j] = stack.pop() if j < HELD else j
        peak = max(peak, slots-len(stack))
        assert len(set(active.values())) == len(active)
        dest = [active[j] for j in inv]
        work = [active[j] for j in carry]
        src = [active[j] for j in fwd]
        for j in fwd:
            freed = active.pop(j)
            if j < HELD:
                stack.append(freed)
        assert len(set(dest+work+src)) == len(dest+work+src)
        draw = [TASKS+slots+carry[0]//WIDTH] if step else []
        waves.append(((inv, work+draw, src), (dest, work, fwd)))
        if step:
            assert len(dest)+len(src) > 8
            critical += 660+(1039 if len(src) > 8 else 1022)
        else:
            critical += 1039 if src else 1022
    assert not active and len(stack) == slots and peak == slots
    assert inverted == HELD and carried == forwarded == TASKS
    print("Run, a, epochs, peak, H", r, a, len(waves), peak, critical)
    return waves, critical, slots


def batches(waves, slots, striped):
    """A tag identifies one 32-byte sector position over all rows."""
    for epoch, wave in enumerate(waves):
        if epoch == 2:
            # Predecessor sector of each field's second half and its final draw.
            edge = [2*j+1 for j in range(HELD+1, TASKS, 2)]
            yield False, True, edge+[2*(TASKS+slots+TILES-1)+1]
        for write, groups in zip((False, True), wave, strict=True):
            if striped:
                groups = (chain.from_iterable(groups),)
            for group in groups:
                tags = [2*block+s for block in group for s in (0, 1)]
                if tags:
                    yield write, False, tags


def hit_rows(rows, capacity, start, slope):
    """Mask of j with start+slope*j < capacity."""
    if slope > 0:
        count = min(rows, max(0, 1+(capacity-1-start)//slope))
        return (1 << count)-1
    if slope < 0:
        miss = min(rows, max(0, 1+(start-capacity)//(-slope)))
        return (1 << rows)-(1 << miss)
    return (1 << rows)-1 if start < capacity else 0


def compressed(trace, rows, sectors_per_row):
    """Use affine stack distance and count each newly dirty residency once."""
    history = []
    previous = {}
    dirty = {}
    full = (1 << rows)-1
    capacity = rows*sectors_per_row
    fills = drains = 0
    for write, edge, tags in trace:
        group = sum(1 << x for x in tags)
        assert group.bit_count() == len(tags)
        prefix = 0
        for x in tags:
            live = 0
            if x in previous:
                before, suffix, old_edge = previous[x]
                middle = 0
                for i in range(len(history)-1, before, -1):
                    middle |= history[i]
                    if middle.bit_count() >= sectors_per_row:
                        break
                if middle.bit_count() < sectors_per_row:
                    a = (history[before] & ~middle).bit_count()
                    b = (group & ~middle).bit_count()
                    same = ((suffix | prefix) & ~middle).bit_count()
                    start = rows*middle.bit_count()+(rows-1)*a+same
                    live = hit_rows(rows, capacity, start, b-a)
                # The rotated visit at bootstrap only touches held fields and
                # one cold draw. Their next ordinary visit is cold, too.
                assert not old_edge or not live
            if edge:
                assert live == (full if x < 2*TASKS else 0)
            retained = dirty.get(x, 0) & live
            if write:
                drains += rows-retained.bit_count()
                dirty[x] = full
            else:
                fills += rows-live.bit_count()
                dirty[x] = retained
            prefix |= 1 << x
            previous[x] = len(history), group ^ prefix, edge
        history.append(group)
    return fills, drains


def literal(trace, rows, sectors_per_row):
    """Small independent sector trace with explicit evictions and final drain."""
    cache = OrderedDict()
    fills = drains = 0
    for write, edge, tags in trace:
        for row in range(rows):
            i = (row-1) % rows if edge else row
            for x in tags:
                sector = x*rows+i
                old = cache.pop(sector, None)
                if old is None:
                    fills += not write
                    if len(cache) == rows*sectors_per_row:
                        drains += cache.popitem(last=False)[1]
                cache[sector] = bool(old or write)
    return fills, drains+sum(cache.values())


def panel(r, a):
    waves, critical, slots = schedule(r, a)
    gain = 4999.562*(264245-critical)*20480/8033501696-(len(waves)-130)*1.395411
    required = 4999.562*.02382*32/31
    for striped in (False, True):
        trace = list(batches(waves, slots, striped))
        if r == 10 and a == 2:
            assert compressed(trace, 4, 224) == literal(trace, 4, 224)
        for sectors in CAPACITIES:
            fills, drains = compressed(trace, ROWS, sectors)
            traffic = 176+(fills+drains)/32768
            baseline = 445.390625 if striped or sectors == 192 else 360.140625
            margin = gain-3.2768*(traffic-baseline)-required
            print("Striped, MiB available, fills, drains, MiB total, margin us",
                  int(striped), sectors/64, fills, drains, traffic, round(margin, 6))
            if not striped and sectors == 224 and a > 2 and margin <= 0:
                return


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all placement checks")
    for run in (10, 9, 8, 7):
        for preload in range(2, 23-2*run, 2):
            panel(run, preload)
