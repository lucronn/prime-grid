"""Cross-launch work-image reuse bounds for the staged eleven-field square."""

from collections import Counter, OrderedDict
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
from itertools import chain, permutations, product
from math import ceil

from gfn_discovery_shift_order import half_field, schedule, words
from gfn_family_column_slots import SELECT
from gfn_family_four_incidence import (
    BLOCKS, FIELDS, IMAGE, ROWS, SHARED, STAGED, TILES, column, dispatch, geometry,
    panels, port_data, rounded,
)


COLUMNS = 2*TILES
SECTOR = 32
EDGE = 64
MIB = 1 << 20
ACTIVE = 3*BLOCKS
BUDGET = Fraction("93490.705158")


def epochs():
    """Get the table used by the generated port and verify the pricing control."""
    from gfn_family_packet_stream import DIGESTS

    with redirect_stdout(None):
        data = port_data(panels()["high"],False)
        geometry(data[rounded.LAYOUT])
        dispatch(data)
        table = data[column.TABLE]
        blocks = words(table,143)[:-1]
    # Compare the exact text with the digest of the archived B confirmation.
    assert sha256(table.encode()).hexdigest() == DIGESTS["gfn_family_column.inc"]
    clean = [[word & ~SELECT for word in row] for row in blocks]
    schedule(clean)
    return clean


def batches(epochs, action):
    """Return whole epochs of (field, half-column), nearest to the cut first."""
    result = []
    for row in reversed(epochs) if action == 1 else epochs:
        jobs = []
        for word in row:
            if word & 3 == action:
                plane, half = divmod(half_field(word),2)
                tile, field = divmod(plane,FIELDS)
                jobs.append((field,2*tile+half))
        if jobs:
            result.append(jobs)
    seen = Counter(chain.from_iterable(result))
    assert len(seen) == FIELDS*COLUMNS and set(seen.values()) == {1}
    return result


def upper(groups, rows, columns, capacity, active):
    """Upper bound in whole intersection units. Capacity uses the same units.

    Walk epochs outward from the cut. All columns in preceding groups must
    occur in the reuse gap. For the row of rank r (zero based), at least
    max(0,r+1-active) prior rows have touched every column in their field.
    Take the union, allowing the greatest possible overlap with the columns.
    """
    used = Counter()
    limit = rows*len({f for epoch in groups for f,_ in epoch})
    width = possible = 0
    for group in groups:
        room = capacity-rows*sum(used.values())
        if room <= 0:
            break
        marginal = columns-max(used.values(),default=0)
        # At most (room-1)//marginal completed rows can precede a hit.
        if marginal:
            limit = min(limit,active+(room-1)//marginal)
        used.update(f for f,_ in group)
        # Each extra eligible column in the widest field can contribute
        # at most once per row rank below the current prefix limit.
        updated = max(used.values())
        possible += (updated-width)*limit
        width = updated
    # Every hit must have been resident at the cut itself.
    return min(capacity,possible)


def small():
    """Exhaust all within-epoch sector orders, row interleavings and cache sizes."""
    cases = 0
    broken = [0,0]
    examples = (
        (2,3,[[(0,0)],[(0,1),(0,2)]]),
        (2,3,[[(0,0)],[(0,1)],[(0,2)]]),
        (1,2,[[(0,0),(1,1)],[(1,0),(0,1)]]),
    )
    for rows,columns,groups in examples:
        epochs = [[(f,c,r) for f,c in group for r in range(rows)] for group in groups]
        items = list(chain.from_iterable(epochs))
        bound = {(cap,w): upper(groups,rows,columns,cap,w)
                 for cap in range(1,len(items)+1) for w in (1,2)}
        for order in permutations(items):
            partial = Counter()
            peak = 0
            for field,_,row in order:
                partial[field,row] += 1
                peak = max(peak,len(partial))
                if partial[field,row] == columns:
                    del partial[field,row]
            assert not partial and peak <= 2
            for parts in product(*(permutations(g) for g in reversed(epochs))):
                left = list(chain.from_iterable(parts))
                gaps = []
                for i,x in enumerate(order):
                    later = set(left[left.index(x)+1:])
                    gaps.append(len(later.union(order[:i])))
                for cap in range(1,len(items)+1):
                    hits = sum(g < cap for g in gaps)
                    assert hits <= bound[cap,peak]
                    broken[0] += hits > bound[cap,1]
                    broken[1] += hits > bound[max(1,cap-1),peak]
                    cases += 1
    assert all(broken)
    print("Small gap checks, false one-block or smaller-cache bounds rejected",cases,*broken)


def serial(groups, action, capacity):
    """An idealized serial work-only trace with actual 32-byte sector addresses.

    Reverse the inverse handoff to put columns on the left again. Reversal
    preserves the distinct addresses strictly between the two occurrences.
    """
    slots = capacity//SECTOR
    needed = ceil(slots/(2*ROWS))
    near = []
    for jobs in groups:
        # Pick an ascending CTA order in forward time on both sides.
        near.extend(reversed(jobs) if action == 1 else jobs)
        if len(near) >= needed:
            break
    cache = OrderedDict()
    for field,c in reversed(near[:needed]):
        tile,half = divmod(c,2)
        base = 4*ROWS*(tile*FIELDS+field)+2*half
        for r in range(ROWS):
            p = r if action==1 else ROWS-1-r
            for s in (0,1) if action==1 else (1,0):
                cache[base+4*p+s] = None
    assert len(cache)==slots
    # The first field alone covers at least a whole cache in this trace.
    assert slots <= ROWS*2*COLUMNS
    hits = 0
    for n in range(slots//(2*COLUMNS)):
        field = 0 if action==1 else FIELDS-1
        block = n if action==1 else ROWS-1-n
        row = (block >> 1) ^ (511 if block & 1 else 0)
        start = 512+16*(row%32)+row//32
        mask = (start&3)*4 if action==1 else (start&1)*8
        for index in range(2*COLUMNS):
            pos = index if action==1 else 2*COLUMNS-1-index
            register, sector = divmod(pos,32)
            tile = 8*(register^mask)+sector//4
            address = 4*((tile*FIELDS+field)*ROWS+row)+sector%4
            if address in cache:
                hits += 1
                cache.move_to_end(address)
            else:
                cache.popitem(last=False)
                cache[address] = None
    return hits*SECTOR


def campaign():
    """Reprice only internal handoffs on eligible full mixed intervals."""
    from gfn_family_distinct import CAPACITIES, PLANS, menu
    from gfn_discovery import MIXED

    remaining = PLANS[1].jobs
    levels = [(b-2*s,n) for b,row in CAPACITIES.items()
              for s,n in zip(menu.SHIFTS,row,strict=True)]
    minimum = 0
    for spans,available in sorted(levels):
        take = min(available,remaining)
        minimum += spans*take
        remaining -= take
    assert not remaining and minimum==490_650_619
    maximizing = 491_049_068  # Distinct full mixed spans, gfn_family_intervals.md.
    intervals,remainder = divmod(menu.M,MIXED)
    assert intervals==661 and remainder==0 and MIXED==1584
    boundaries = intervals*(MIXED-1)
    slopes = [Fraction(n*boundaries,menu.YEAR*1000) for n in (minimum,maximizing)]
    print("Boundaries per span, years per microsecond",boundaries,*map(float,slopes))
    for pct in (1,5):
        print("Net microseconds for %",pct,*[float(BUDGET*pct/(100*x)) for x in reversed(slopes)])
    return slopes


def check():
    small()
    table = epochs()
    slopes = campaign()
    for size in (3*MIB,7*MIB//2,4*MIB):
        bound = 0
        for action in (1,2):
            groups = batches(table,action)
            counts = [EDGE*upper(groups,ROWS,COLUMNS,size//EDGE,a)
                      for a in (1,ACTIVE,FIELDS*ROWS)]
            trace = serial(groups,action,size)
            assert trace <= counts[0] <= counts[1] <= counts[2] <= size
            print("Cache, direction, serial hits, caps (one, 120, unlimited rows)",
                  size,action,trace,*counts)
            bound += counts[1]
        print("Both cuts, avoided bytes at two transfers per hit",2*bound)
    # The alternatives below are separate counterfactuals. Mixing them
    # would change both the LRU trace and the storage available at each cut.
    for name,saved in [("full image",4*IMAGE),("LRU",2*bound),("ideal cache",16*MIB),
                       ("spare shared",2*78*(SHARED-STAGED)),("all shared",2*78*SHARED)]:
        micros = Fraction(saved,320_000)
        print(name,"bytes, us, campaign % range",saved,float(micros),
              *[float(100*micros*s/BUDGET) for s in slopes])


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable the schedule and cache checks")
    check()
