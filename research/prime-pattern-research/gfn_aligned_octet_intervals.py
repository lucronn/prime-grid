"""Charge column root reloads only across sufficiently large epoch unions."""

from collections import OrderedDict
from decimal import Decimal as D, ROUND_CEILING, localcontext
from itertools import product

import gfn_aligned_octet_seam as seam
import gfn_aligned_octet_tile_price as price
from gfn_aligned_octet_rootsets import FIELDS, REQUESTS, indexed, root_offsets
from gfn_aligned_octet_tile_price import BARRIER, HALF_WEIGHT, paths, tile_paths


PER_FIELD = len(root_offsets())
ROOTS = FIELDS*PER_FIELD
ROWS = seam.work.lru.ROWS
TASKS = seam.TASKS


def trace_masks(plan):
    """An integer bit represents one sector position over all 512 rows."""
    masks = []
    directions = []
    requests = 0
    for i, (inv, carry, fwd) in enumerate(plan):
        tasks = inv+carry+fwd
        groups = tasks.copy()
        requests += 4*len(tasks)
        if carry:
            groups.append(TASKS+carry[0]//22)
            requests += 2
        mask = sum(3 << (2*j) for j in groups)
        assert mask.bit_count() == 2*len(groups)
        if i == 2:
            assert carry[0] == 0
            edge = sum(2 << (2*j) for j in seam.NEEDED | {TASKS+127})
            assert not (mask & edge) and edge.bit_count() == 12
            mask |= edge
            requests += 12
        masks.append(mask)
        directions.append(({j//2 % FIELDS for j in inv}, {j//2 % FIELDS for j in fwd}))
    assert requests*ROWS == REQUESTS
    return masks, directions


def reloads(masks, active, free):
    """At most one miss per active epoch. Test inclusive gaps between them."""
    misses = 0
    window = 0
    for mask, touched in zip(masks, active, strict=True):
        assert mask.bit_count() <= free
        window |= mask
        if touched:
            if not misses or window.bit_count() > free:
                misses += 1
            window = mask
    return misses


def ceiling(plan, ways):
    free = ways*8192-ROOTS
    masks, directions = trace_masks(plan)
    total = 0
    for field in range(FIELDS):
        counts = []
        for use_i, use_f in ((True, False), (False, True), (True, True)):
            active = [(use_i and field in inv) or (use_f and field in fwd)
                      for inv, fwd in directions]
            counts.append(reloads(masks, active, free//ROWS))
        total += PER_FIELD*max(counts)
    return min(total, ROOTS*(1+REQUESTS//(free+1)))


def exhaustive_check():
    """Two roots and four data tags in four ways, including repeat reads."""
    epochs = [(), (0,), (2, 0, 3), (4, 1, 0, 5, 0), (2, 3, 1), (1, 4, 0, 2, 1),
              (3, 5), (0, 1, 3, 4), (2, 5, 0, 1), (1, 5, 0, 3, 0)]
    examples = tight = 0
    for trace in product(epochs, repeat=4):
        cache = OrderedDict()
        fills = 0
        masks = []
        active = []
        for epoch in trace:
            masks.append(sum(1 << j for j in set(epoch) if j >= 2))
            active.append(0 in epoch)
            for tag in epoch:
                if tag in cache:
                    cache.move_to_end(tag)
                else:
                    fills += tag == 0
                    if len(cache) == 4:
                        cache.popitem(last=False)
                    cache[tag] = True
        cap = reloads(masks, active, 2)
        assert fills <= cap
        examples += 1
        tight += fills == cap and cap > 1
    assert tight
    print("Enumerated traces, tight with reload", examples, tight)


def replay(plan, striped, ways):
    trace = seam.work.trace_for(plan, striped)
    available = (ways*8192-ROOTS)//ROWS
    fills, drains = seam.work.lru.compressed(trace, ROWS, available)
    assert fills-drains == 4*32768+512
    scaled = seam.work.lru.compressed(trace, 2, available)
    assert scaled == seam.work.lru.literal(trace, 2, available)
    control = (445.390625 if striped or ways == 12 else 360.140625)-176
    charge = ceiling(plan, ways)
    return fills+drains-int(control*32768), charge


def compare(plan):
    saved = []
    for a in (3, 1):
        h, epochs = seam.score(plan, a)
        saved.append((tile_paths(paths(a))-h)*HALF_WEIGHT+(146-epochs)*BARRIER)
    assert saved[0] == saved[1]
    return saved[0]


def panel():
    passed = []
    for run, adjacent in product(range(7, 11), (False, True)):
        base = seam.work.make_plan(run, adjacent)[0]
        for shortened in (False, True):
            plan = seam.move(base) if shortened else base
            room = seam.ROOM+compare(plan)
            margins = []
            for striped, ways in product((False, True), (14, 12, 16)):
                excess, charge = replay(plan, striped, ways)
                margin = room-D(excess+charge)/10000
                margins.append(margin)
                if len(margins) == 1:
                    print(run, int(adjacent), int(shortened), "phase14 data, root us, margin",
                          D(excess)/10000, D(charge)/10000, round(margin, 6))
                    if margin <= 0:
                        break
            if len(margins) > 1:
                print("Margins phase then striped, 14,12,16", *(round(m, 6) for m in margins))
                if min(margins) > 0:
                    passed.append((run, adjacent, shortened))
    print("For indexed check", passed)
    return passed


def set_panel(plan):
    room = seam.ROOM+compare(plan)
    results = []
    for name, striped, ways, control, bare, extra, fills, peak in indexed(plan):
        assert 0 < peak < ways and extra >= 0 and fills >= ROOTS
        excess = D(bare-control)/10000
        full = excess+D(extra+fills)/10000
        results.append((room-full, room-excess))
        print(name, int(striped), ways, "data, reserve, roots, full margin, free margin",
              excess, D(extra)/10000, D(fills)/10000, round(room-full, 6), round(room-excess, 6))
    assert len(results) == 18
    print("Number passing with full or free roots", *(sum(m > 0 for m in margins)
                                                       for margins in zip(*results, strict=True)))
    return room-min(row[0] for row in results)


def matched_control():
    # Full data cache and no root fills. Only five instructions distinguish the middles.
    extra = price.STEP*price.PLANES*37/price.WORK
    # Since mixed and plain have different slice lengths, apply their campaign weights.
    mixed = D(1_600_003)*313_882_283
    plain = D(1_600_003)*price.PLAIN+D("1.05")*3_187_191*price.carry.SPAN
    change = extra*(mixed+plain)/(mixed*32/33+plain*31/32)
    print("Matched change in headroom", round(change, 9))
    passes = []
    for run, adjacent in product(range(7, 11), (False, True)):
        original = seam.work.make_plan(run, adjacent)[0]
        for plan in (original, seam.move(original)):
            trace = seam.work.trace_for(plan, False)
            data = sum(seam.work.lru.compressed(trace, ROWS, 224))
            excess = data-int((360.140625-176)*32768)
            room = seam.ROOM+compare(plan)-change
            margin = room-D(excess)/10000
            if margin > 0:
                passes.append((run, adjacent, plan is not original))
                charges = [(D(bare-control)/10000, name, striped, ways)
                           for name, striped, ways, control, bare, *_ in indexed(plan)]
                largest, *case = max(charges)
                assert room < largest
                print("Matched free-root survivor", passes[-1], round(margin, 6),
                      "indexed worst", *case, largest, round(room-largest, 6))
    assert passes == [(8, False, True)]


def campaign(plan, worst):
    windows = int((D(2)**(price.DEPTH-44)).to_integral_value(rounding=ROUND_CEILING))
    bits = 44+D(windows).ln()/D(2).ln()
    late = (windows-(1 << 26))*price.FEE/price.YEAR
    moment = price.fourth_ceiling(price.LIVE)
    mixed, overhead, retry, fixed = price.proof_cost(
        942856113619723935324372560386171812349739009,
        1136119556520794264209259743558914178603810817, D("18.919517"))
    assert mixed == 313_882_283
    gain = [x+compare(plan) for x in price.load_gains(price.REFERENCE["minimum"])]
    for density, jobs in ((D(1), 1_600_003), (D(".99"), 1_616_166)):
        target, historical, _ = price.TARGETS[density]
        score, starts, _ = price.supply_score(jobs, density*price.PROBABILITY*bits, moment)
        assert score >= target
        print("Density, score, starts", density, round(score, 13), starts)
        print("Traffic, middle credit, years .62 and full, saved %, speedup, vs cooperative years")
        for charge in (seam.debit(plan), worst):
            for credit in (0, 5, 42):
                m, p = price.new_rates([g-charge for g in gain], credit)
                primary = overhead+(mixed*m+price.PLAIN*p)/1000
                restart = retry+D("1.05")*price.carry.SPAN*max(m, p)/1000
                cost = (jobs*primary+starts*restart+fixed+3*86400)/price.YEAR+price.EARLY
                total = cost+D(".62")*late
                if density == 1 and charge != worst and credit == 42:
                    assert abs(total-D("112485.765250")) < D(".000001")
                assert total > historical
                values = [total, cost+late, 100*(1-total/historical), historical/total,
                          price.V_TOTALS[density]-total]
                print(round(charge, 6), credit, *(round(x, 6) for x in values))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    exhaustive_check()
    survivors = panel()
    assert survivors == [(10, True, True)]
    winner = seam.move(seam.work.make_plan(10, True)[0])
    debit = set_panel(winner)
    assert debit == D("115.0209")
    with localcontext() as context:
        context.prec = 60
        matched_control()
        campaign(winner, debit)
