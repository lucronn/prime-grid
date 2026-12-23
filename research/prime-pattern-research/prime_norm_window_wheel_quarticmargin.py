"""A slower-clock comparison using both multiplier parities and fresh M4 scans."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from itertools import accumulate, product
from json import loads
from math import log1p
from pathlib import Path
from tempfile import TemporaryDirectory

import prime_norm_window_wheel_quarticeven as even
from prime_norm_window_wheel_quarticeven import device, draw, q, reference, score


SEEDS = (20261220393, 20261220394)
RATE = D("1.6")
TARGET = D(".50005")


def search(counts, charges):
    prefix = [0]+list(accumulate(counts))
    times = {k: tuple(map(float, device.fifo.publication(k, RATE))) for k in (52, 56, 59, 60)}
    hazards = {k: [0]+[-log1p(-k*float(q.EULER)/(4*q.last(i)+1)) for i in range(len(counts))]
               for k in times}
    openings = [(1, 3), (1, 4), (2, 4), (2, 6)]
    proposals = {}
    tested = 0
    for (first, second), length, util, cap in product(
            openings, range(0, 73, 2), range(86, 97, 2), (8, 12, 16, 20, 24, 32)):
        stages = [(52, first), (56, second)]
        if length == 72:
            stages.append((59, len(counts)))
        else:
            if length:
                stages.append((59, second+length))
            stages.append((60, len(counts)))
        years, plan = device.allocate(prefix, times, hazards, stages, util, cap, charges)
        tested += 1
        proposals.setdefault(tuple(plan), (years, util, cap))
    return choose(counts, charges, proposals, tested)


def choose(counts, charges, proposals, tested):
    """Pad the cheapest feasible schedules until both independent scores pass."""
    prefix = [0]+list(accumulate(counts))
    best = D("Infinity")
    reviewed = rejected = 0
    for candidate, (estimate, util, cap) in sorted(proposals.items(), key=lambda item: item[1]):
        if estimate > float(best)+1e-6:
            break
        reviewed += 1
        plan = list(candidate)
        ends = [row[1] for row in plan]
        depths = [row[0] for row in plan]
        slots = []
        for i, (depth, end, used, quota) in enumerate(plan):
            if not i or depths[i-1] != depth:
                first = ends[i-1] if i else 0
                taken = 0
            cohort = prefix[end]-prefix[first]
            assert quota == util*153*cohort//(1000*depth)
            taken += used
            slots.append((used, quota, cohort, 0))
        assert abs(float(device.calendar(plan, RATE, charges)[0])-estimate) < 1e-6
        depth, end, last, quota = plan[-1]
        for extra in range(0, quota-taken+1, 512):
            slots[-1] = last+extra, quota, cohort, 0
            plan[-1] = depth, end, last+extra, quota
            with redirect_stdout(None):
                rational = score(slots, 17, ends, depths)
            standard = device.verify(counts, plan)[0]
            if min(standard, rational) < TARGET:
                continue
            elapsed = device.calendar(plan, RATE, charges)[0]
            if elapsed < best:
                final = plan.copy()
                details = util, cap, extra, standard, rational
                best = elapsed
            break
        else:
            rejected += 1
    assert best.is_finite()
    print("proposals, unique, checked, rejected", tested, len(proposals), reviewed, rejected)
    print("utilization, cap, padding, scores", *details)
    print("frozen", final)
    return final


def prepare(even_rows, even_counts):
    original = next(c for mode, bits, _, c in loads(device.CACHE.read_text())
                    if (mode, bits) == device.KEY)
    rows = {**even_rows, **reference.widths()}
    counts = [a+b for a, b in zip(original, even_counts, strict=True)]
    assert sum(rows.values()) == 218911112 and sum(counts) == 31627403
    baseline, old_charges, charges = even.charges_for(rows, original, even.OUTER)
    target = min(device.calendar(baseline, ns, old_charges)[0] for ns in (.8, 1))
    plan = search(counts, charges)
    return rows, counts, charges, plan, target


def one_year(charges):
    primary, fixed, handoff = charges
    full = primary*(4*q.START-1)+handoff
    attempts = int((q.YEAR-fixed)//full)
    required = 1-(D(".5")-device.fifo.LOSS)**(D(1)/attempts)
    nominal = 17*q.EULER/(4*q.START+1)
    assert fixed+full*attempts <= q.YEAR < fixed+full*(attempts+1)
    print("minimum slot days, full attempts, total days, next total days", full/86400, attempts,
          (fixed+full*attempts)/86400, (fixed+full*(attempts+1))/86400)
    print("required success, nominal TF17, lift, nominal pre-debit success", required, nominal,
          required/nominal, 1-(1-nominal)**attempts)


def projections(plan, counts, charges, target):
    primary, fixed, handoff = charges
    slots = sum(row[2] for row in plan)
    result, shortage = device.verify(counts, plan)
    assert result >= TARGET
    print("slots, score and shortage", slots, round(result, 12), round(shortage, 12))
    for ns in (D(".8"), D(1), RATE, D("1.8"), D(2)):
        years, cpu, gpu, other, squares = device.calendar(plan, ns, charges)
        assert abs(years-device.forward(plan, ns, charges)) < D("1e-24")
        print("ns, total, scan, gpu, other years, saving %, speedup", ns, *(round(z, 8) for z in
              (years, cpu, gpu, other, 100*(1-years/target), target/years)))
    # A release time is affine in the price per phase. Take the binding constraint.
    budget = target*q.YEAR-fixed-handoff*slots
    max_scan = max_square = D("Infinity")
    for (start, done), (unit, check) in zip(device.releases(plan, 0), device.releases(plan, 1),
                                            strict=True):
        assert done == check and unit > start
        max_scan = min(max_scan, (budget-start-primary*(squares-done))/(unit-start))
        max_square = min(max_square, (budget-start-RATE*(unit-start))/(squares-done))
    assert abs(device.forward(plan, max_scan, charges)-target) < D("1e-24")
    assert abs(device.forward(plan, RATE, (max_square, fixed, handoff))-target) < D("1e-24")
    print("squares, ns break-even, added us break-even", squares,
          round(max_scan, 10), round((max_square-primary)*10**6, 8))
    for kw in ({"rate": D(".99")}, {"thinning": D(".88")}, {"variance": D(200)}):
        print(kw, "score", round(device.verify(counts, plan, **kw)[0], 10))
    return device.calendar(plan, RATE, charges)[0] < target


def physical(folder, rows, counts, charges, plan, target):
    ends = [row[1] for row in plan]
    depths = [row[0] for row in plan]
    assert ends == [1, 3, 7, 14, 25, 35, 43, 49, 53]
    assert depths == [52, 56]+[59]*3+[60]*4
    assert [row[2] for row in plan] == [51513, 94954, 178540, 306871, 469681,
                                        407674, 317288, 233987, 143670]
    one_year(charges)
    projected = projections(plan, counts, charges, target)
    previous = set(draw([52, 56, 60, 61], even.SEED+1))
    for seed in SEEDS:
        fresh = draw(depths, seed)[len(reference.SMALL):]
        assert previous.isdisjoint(fresh)
        previous.update(fresh)
    intervals, times = even.profile(folder, rows, counts, plan, SEEDS)
    slots = []
    for i, ((n, m), (depth, end, amount, quota)) in enumerate(zip(intervals, plan, strict=True)):
        if not i or depth != depths[i-1]:
            raw = deep = 0
        raw += n
        deep += m
        assert quota == 94*153*raw//(1000*depth)
        slots.append((amount, quota, raw, deep))
    assert score(slots, 17, ends, depths) >= TARGET
    observed = score(slots, 18, ends, depths)
    primary, fixed, handoff = charges
    cpu = gpu = D(0)
    over = 0
    for i, (k, end, amount, _) in enumerate(plan):
        width = end-(ends[i-1] if i else 0)
        size = q.BIN*width
        sample = times[i]
        limits = [10000+ns*size for ns in (D(".8"), RATE)]
        failures = [sum(t > limit for t in sample) for limit in limits]
        over += failures[1]
        split = len(sample)//2
        peaks = [max(sample[:split]), max(sample[split:])]
        print("depth, end, worst ratios by seed, overruns .8 and 1.6", k, end,
              [float(round(peak/limits[1], 6)) for peak in peaks], failures)
        setup, slope = device.fifo.publication(k, D(max(sample))/size)
        cpu += setup+slope*width
        gpu = max(cpu, gpu)+amount*(4*q.last(end-1)-1)*primary
    worst = (gpu+fixed+sum(row[2] for row in plan)*handoff)/q.YEAR
    passed = projected and observed >= D(".5") and not over and worst < target
    print("visits, overruns, worst scan, worst years, target, pass", sum(map(len, times)), over,
          round(cpu/q.YEAR, 6), round(worst, 6), round(target, 6), passed)


def main():
    with TemporaryDirectory(prefix="quartic-margin-") as tmp:
        folder = Path(tmp)
        even_rows = even.physical_rows()
        even_counts = even.periodic(folder, even_rows)
        physical(folder, *prepare(even_rows, even_counts))


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 60
        main()
