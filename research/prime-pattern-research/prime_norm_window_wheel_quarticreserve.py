"""Fixed quartic queues minimizing elapsed time under a slower CPU scan price."""

from decimal import Decimal as D, localcontext
from itertools import accumulate, product
from json import loads
from math import expm1, floor, log1p

from prime_norm_window_wheel_quarticramp import (
    BATCHES, CACHE, CHARGES, KEY, REFERENCE, calendar, envelope, failure, fifo, q, verify,
)


OPENING = [(52, 2), (56, 6)]
ORIGINAL_ENDS = [11, 16, 22, 28, 34, 41, 48, 56, 64, 72, 81, 90, 99, 107, 113, 117, 119]


def templates(size):
    yield "57", OPENING+[(57, size)]
    for low, high in product((0, 4, 8, 12, 16, 24, 32, 48, 64, 96), range(4, 121, 4)):
        middle = [(57, 6+low)] if low else []
        yield "mixed", OPENING+middle+[(58, 6+low+high), (57, size)]
    yield "58", OPENING+[(58, size)]


def allocate(prefix, times, hazards, stages, utilization, width_cap, charges=CHARGES):
    primary, fixed, handoff = map(float, charges)
    limit = .5-float(fifo.LOSS)
    end = total = 0
    cpu = gpu = 0.
    completed = []
    plan = []
    for depth, stop in stages:
        setup, slope = times[depth]
        start = end
        offered = 0
        hazard = loss = 0.
        while end < stop:
            width = min(width_cap, max(2, floor((gpu-cpu-setup)/slope)))
            if depth <= 56:
                width = stop-end
            width = min(width, stop-end)
            end += width
            n = prefix[end]-prefix[start]
            quota = n*153*utilization//(1000*depth)
            slots = quota-offered
            h = hazards[depth][end]
            if not offered:
                first = h
            loss += h/first*envelope(15.3*n/depth, quota, first, 100.)
            cpu += setup+width*slope
            gpu = max(gpu, cpu)
            price = primary*(4*q.last(end-1)-1)
            if failure(completed+[(expm1(hazard+h*slots), loss)]) <= limit:
                lo, hi = 0, slots
                while lo+1 < hi:
                    at = (lo+hi)//2
                    if failure(completed+[(expm1(hazard+h*at), loss)]) <= limit:
                        hi = at
                    else:
                        lo = at
                plan.append((depth, end, hi, quota))
                worst = (gpu+price*hi+fixed+(total+hi)*handoff)/q.YEAR
                return worst, plan
            gpu += price*slots
            hazard += h*slots
            offered = quota
            total += slots
            plan.append((depth, end, slots, quota))
        completed.append((expm1(hazard), loss))
    raise AssertionError("insufficient capacity")


def price_limit(plan):
    # For each possible binding release, evaluate its affine time in ns per phase.
    primary, fixed, handoff = CHARGES
    fixed += handoff*sum(r[2] for r in plan)
    positions = sum(amount*(4*q.last(end-1)-1) for _, end, amount, _ in plan)
    setup = slope = D(0)
    end = 0
    lines = []
    for depth, stop, amount, _ in plan:
        repeated, unit = fifo.publication(depth, 1)
        setup += repeated
        slope += unit*(stop-end)
        lines.append((fixed+setup+positions*primary, slope))
        end = stop
        positions -= amount*(4*q.last(end-1)-1)
    for rate in (D(".8"), D(1)):
        elapsed = max(c+s*rate for c, s in lines)/q.YEAR
        assert abs(elapsed-calendar(plan, rate)[0]) < D("1e-25")
    return min(((REFERENCE*q.YEAR-c)/s, j+1) for j, (c, s) in enumerate(lines))


def original(prefix):
    mixed = []
    start = prior = 0
    for depth, end in OPENING+[(58, j) for j in ORIGINAL_ENDS]:
        if not mixed or mixed[-1][0] != depth:
            start = mixed[-1][1] if mixed else 0
            prior = 0
        quota = 92*153*(prefix[end]-prefix[start])//(1000*depth)
        used = 2119325 if end == ORIGINAL_ENDS[-1] else quota
        mixed.append((depth, end, used-prior, quota))
        prior = used
    uniform = [(57, end, used-prev, quota) for (end, used, quota), prev in
               zip(BATCHES, [0]+[x[1] for x in BATCHES])]
    return uniform, mixed


def experiment(counts):
    prefix = [0]+list(accumulate(counts))
    times = {k: tuple(map(float, fifo.publication(k, 1))) for k in (52, 56, 57, 58)}
    hazards = {k: [0]+[-log1p(-k*float(q.EULER)/(4*q.last(i)+1)) for i in range(len(counts))]
               for k in times}
    for plan in original(prefix):
        print("reference", *(round(calendar(plan, rate)[0], 5) for rate in (.8, 1)),
              round(verify(counts, plan)[0], 12))
    best = {}
    tested = 0
    for (kind, stages), util, cap in product(templates(len(counts)), (88, 90, 92, 94, 96),
                                             (12, 16, 20, 24, 32)):
        elapsed, plan = allocate(prefix, times, hazards, stages, util, cap)
        tested += 1
        if kind == "mixed" and len({row[0] for row in plan[2:]}) == 1:
            continue
        if kind not in best or elapsed < best[kind][0]:
            best[kind] = elapsed, plan, util, cap
    print("tested", tested)
    for kind, (years, plan, util, cap) in best.items():
        score, penalty = verify(counts, plan)
        depth, end, slots, quota = plan[-1]
        fewer = plan[:-1]+[(depth, end, slots-1, quota)]
        assert verify(counts, fewer)[0] < D(".5") <= score
        fast, slow = (calendar(plan, rate)[0] for rate in (.8, 1))
        assert abs(float(slow)-years) < 1e-6
        print(kind, util, cap, len(plan), sum(row[2] for row in plan), round(fast, 5),
              round(slow, 5), round(score, 12), round(penalty, 10), price_limit(plan))
    _, winner, _, _ = min(best.values(), key=lambda row: row[0])
    print("winner", winner)
    for ns in (.8, 1):
        elapsed, cpu, gpu, fixed, squares = calendar(winner, ns)
        print("ns, CPU, GPU, fixed, idle, squares, saved %, speed", ns,
              *(round(x, 5) for x in (cpu, gpu, fixed, elapsed-gpu-fixed)), squares,
              round(100*(1-elapsed/REFERENCE), 6), round(REFERENCE/elapsed, 6))
    for kw in ({"rate": D(".99")}, {"thinning": D(".88")}, {"variance": D(200)}):
        print(kw, round(verify(counts, winner, **kw)[0], 10))
    return winner


def physical_check(plan):
    from pathlib import Path
    from statistics import median
    from prime_norm_window_wheel_quarticrampcheck import measured, score

    depths = [r[0] for r in plan]
    ends = [r[1] for r in plan]
    assert ends == [2, 6, 17, 18, 30, 43, 57, 71, 85, 98, 109, 117]
    assert depths == [52, 56, 57, 57]+[58]*8
    assert sum(row[2] for row in plan) == 2267204
    executable = Path("/tmp")/Path(__file__).stem
    intervals, times = measured(ends, depths, executable, 20261220378)
    slots = []
    ratios = []
    for i, (amount, quota) in enumerate((row[2], row[3]) for row in plan):
        if not i or depths[i] != depths[i-1]:
            raw = deep = 0
        n, survivors = intervals[i]
        raw += n
        deep += survivors
        assert quota == 94*153*raw//(1000*depths[i])
        slots.append((amount, quota, raw, deep))
        ratios.append(deep*18/(raw*17))
    print("TF17, TF18 total, prefix ratios", *map(sum, zip(*intervals)), min(ratios), max(ratios))
    score(slots, 17, ends, depths)
    score(slots, 18, ends, depths)
    sizes = [(b-a)*q.BIN for a, b in zip([0]+ends, ends)]
    fractions = [[x/(10000+size) for x in sample] for size, sample in zip(sizes, times)]
    print("max median, max, over budget", max(map(median, fractions)), max(map(max, fractions)),
          sum(x > 1 for row in fractions for x in row))
    primary, fixed, handoff = CHARGES
    for aggregate in (median, max):
        cpu = gpu = D(0)
        rates = []
        for (depth, end, amount, quota), sample, size in zip(plan, times, sizes):
            ns = D(str(aggregate(sample)))/size
            rates.append(ns)
            setup, slope = fifo.publication(depth, ns)
            cpu += setup+slope*(size//q.BIN)
            gpu = max(gpu, cpu)+primary*amount*(4*q.last(end-1)-1)
        years = (gpu+fixed+handoff*2267204)/q.YEAR
        print(aggregate.__name__, "ns min, max, CPU years, calendar years",
              *(round(x, 6) for x in (min(rates), max(rates), cpu/q.YEAR, years)))


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 44
        histogram = next(c for name, k, raw, c in loads(CACHE.read_text()) if (name, k) == KEY)
        assert sum(histogram) == 15993105 and sum(histogram[:119]) == 9303169
        physical_check(experiment(histogram))
