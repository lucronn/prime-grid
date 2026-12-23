"""Count the second sign cohort and price the frozen full-Horner implementation."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from itertools import accumulate, product
from json import loads
from math import log1p, prod
from pathlib import Path
from statistics import mean
from tempfile import TemporaryDirectory

from flint import fmpz

import prime_norm_window_wheel_quarticdualcheck as independent
import prime_norm_window_wheel_quarticmargin as margin
import prime_norm_window_wheel_quarticwitness as witnesses
from prime_norm_window_wheel_quarticnegfields import JOINT_ORDER, catalog
from prime_norm_window_wheel_quarticpanel import DEPTHS, ENDS, SLOTS, cost, even
from prime_norm_window_wheel_quartict4 import inspect_run
from prime_norm_window_wheel_quarticwide import bounds_for, width, m, q

PAIR = "17465505fc034c6080821c1b61f4c7c7"
CLOCK = D("1.6")
SIZE = ENDS[-1]*q.BIN
OLD_PLAN = list(zip(DEPTHS, ENDS, SLOTS, [None]*len(ENDS), strict=True))
SEEDS = (20261220531, 20261220532)
FROZEN = [
    (52, 1, 100835, 100835), (56, 2, 93611, 93611),
    (60, 4, 172792, 172792), (60, 7, 257626, 430418),
    (60, 11, 339714, 770132), (60, 18, 585201, 1355333),
    (61, 23, 403734, 403734), (61, 26, 227769, 642532),
]


def physical():
    original = {v: min(n, SIZE) for v, n in even.reference.widths().items()}
    multipliers = sorted(set(original) | set(even.EVEN) | set(witnesses.ROWS))
    fields = catalog(JOINT_ORDER, multipliers)
    widths = {}
    generators = {}
    twists = added_raw = 0
    peak = replay = D(0)
    for v in multipliers:
        bounds = bounds_for(v, q.IDENTITY)
        cap = min(prod(p for p, _ in fields[v, t]) for t in (-1, 1))
        limit = width(cap, bounds, 6)
        length = min(SIZE, limit)
        assert length > 1
        if v in original:
            assert original[v] <= length
        for s in (-1, 1):
            if (v+s)%3 == 0:
                widths[v, s] = original.get(v, length)
            elif (v+s)%3 == 2:
                assert v in witnesses.ROWS
                widths[v, s] = length
                added_raw += limit
        worst = q.START+length-1
        peak = max(peak, m.range_test(cap, worst, bounds, 6))
        replay = max(replay, D(max(r[0] for r in bounds)*m.cycle(m.WIDE, 2*worst))/cap)
        for t, negative in product((-1, 1), (0, 1)):
            n = m.WIDE if negative else m.SHORT
            for p, roots in fields[v, t if negative else -t]:
                if p not in generators:
                    generators[p] = q.exact_root(p, JOINT_ORDER, (2, 3))
                for z in roots:
                    x = t*z%p
                    assert (x**4+t*x**3+v*x*x+1)%p == 0
                    for a in (q.START, worst):
                        assert q.twist(p, generators[p], JOINT_ORDER, n, a, x)[2] == negative
                        twists += 1
    assert 0 < peak < 1 and 0 < replay < 1 and len(widths) == 633
    old = sum(n for key, n in widths.items() if sum(key)%3 == 0)
    assert old == 63_303_611 and len(multipliers) == 474
    print("Raw through 53 bins, original and added, added full", old, sum(widths.values())-old, added_raw)
    print("Fields, endpoint twists, peak short and wide loads", len(generators), twists,
          round(peak, 10), round(replay, 10))
    return widths, added_raw


def census(folder, widths):
    binary = even.compile_binary(folder, "dual")
    inputs = [f"{v} {n} {s}" for (v, s), n in widths.items()]+[str(ENDS[-1])]
    tables = ({}, {}, {}, {})
    for line in even.read_output(binary, inputs):
        if not line.startswith("row "):
            if line.startswith("bases "):
                histogram = list(map(int, line.split()[1:]))
                assert len(histogram) == len(witnesses.BASES)+1
            else:
                print(line)
            continue
        v, s, *data = map(int, line.split()[1:])
        assert len(data) == ENDS[-1]*4
        for i, table in enumerate(tables):
            assert (v, s) not in table
            table[v, s] = data[i::4]
        for a, b, c, d in zip(*(table[v, s] for table in tables), strict=True):
            assert 0 <= d <= min(b, c) <= max(b, c) <= a and b-d <= a-c
            if (v+s)%3 == 0:
                assert a == c and b == d
    assert all(table.keys() == widths.keys() for table in tables)
    all17, _, eligible17, _ = tables
    old = total(all17, 0)
    assert sum(old) == 9_117_194
    assert sum(histogram) == sum(total(all17, 2))
    assert sum(histogram[:-1]) == sum(total(eligible17, 2))
    print("TF17 old, added, added eligible", sum(old), sum(histogram), sum(histogram[:-1]))
    print("First witness in order, no witness last", *histogram)
    return tables


def total(table, residue=None):
    rows = [counts for key, counts in table.items() if residue is None or sum(key)%3 == residue]
    return [sum(col) for col in zip(*rows, strict=True)]


def costs(added_raw):
    """Price every slot and retain the earlier independent proof allowance."""
    folder = cost.ARCHIVE/PAIR
    with redirect_stdout(None):
        inspect_run(folder, pair=True)
        _, fixed, _ = cost.read(even.OUTER)
    report = loads((folder/"report.json").read_bytes(), parse_float=D)
    pilot = loads((cost.ARCHIVE/even.OUTER/"report.json").read_bytes(), parse_float=D)
    # Remove the earlier signed-row build allowance. Both schedules pay per slot.
    fixed -= 318*pilot["build_seconds"]
    raw_price = D(".001")+8/m.RATE
    fixed += 108_940_267*raw_price
    log = [line.split() for line in report["trial"].splitlines()]
    setup = max(D(row[1]) for row in log if row[0] == "SETUP")
    primary = max(mean(D(row[4])/int(row[3])/1000 for row in log
                       if row[0] == "TIME" and int(row[2]) == arm) for arm in (2, 3))
    slot = report["build_seconds"]+setup+cost.CHARGES[2]
    old = primary, fixed, slot
    new = primary, fixed+added_raw*raw_price+60, slot+60
    assert round(cost.forward(OLD_PLAN, CLOCK, old), 3) == D("308052.525")
    return old, new


def select(counts, charges):
    assert margin.RATE == CLOCK
    prefix = [0]+list(accumulate(counts))
    times = {k: tuple(map(float, cost.fifo.publication(k, CLOCK))) for k in (52, 56, 58, 59, 60, 61)}
    hazards = {k: [0]+[-log1p(-k*float(q.EULER)/(4*q.last(i)+1)) for i in range(len(counts))]
               for k in times}
    openings = [(1, 2), (1, 3), (1, 4), (2, 4), (2, 6)]
    proposals = {}
    tested = 0
    for (first, second), last, util, cap in product(
            openings, (60, 61), range(86, 97, 2), (4, 6, 8, 12, 16)):
        for middle, length in [(58, 0), *product(range(58, last), range(1, 29))]:
            stages = [(52, first), (56, second)]
            if length:
                stages.append((middle, second+length))
            stages.append((last, len(counts)))
            years, plan = cost.allocate(prefix, times, hazards, stages, util, cap, charges)
            proposals.setdefault(tuple(plan), (years, util, cap))
            tested += 1
    return margin.choose(counts, charges, proposals, tested)


def validate_supply(widths, tables):
    before, extended, shallow, deep = tables
    assert independent.check(widths, before, extended)
    assert sum(total(extended, 0)) == 8_611_931
    print("Added TF18 before and after witness", sum(total(extended, 2)), sum(total(deep, 2)))
    counts = total(shallow)
    # Rebuild the pre-expansion schedule and its prefix quotas on this census.
    original = total(shallow, 0)
    old = []
    for i, (k, end, amount, _) in enumerate(OLD_PLAN):
        if not i or k != DEPTHS[i-1]:
            first = ENDS[i-1] if i else 0
        quota = 94*153*sum(original[first:end])//(1000*k)
        old.append((k, end, amount, quota))
    old_score = cost.verify(original, old)[0]
    assert round(old_score, 9) == D(".500081889")
    print("Rebuilt old score", old_score)
    ends = [row[1] for row in FROZEN]
    depths = [row[0] for row in FROZEN]
    slots = []
    for side in (0, 2, None):
        first = total(shallow, side)
        second = total(deep, side)
        ratios = []
        for i, (k, end, amount, quota) in enumerate(FROZEN):
            if not i or k != depths[i-1]:
                start = ends[i-1] if i else 0
            n = sum(first[start:end])
            survivors = sum(second[start:end])
            ratios.append(18*survivors/(17*n))
            if side is None:
                assert quota == 92*153*n//(1000*k)
                slots.append((amount, quota, n, survivors))
        print("Cohort, used TF17, TF18, prefix relative survival", side,
              sum(first[:ends[-1]]), sum(second[:ends[-1]]), min(ratios), max(ratios))
        assert min(ratios) >= .9
    assert even.score(slots, 17, ends, depths) >= margin.TARGET
    assert even.score(slots, 18, ends, depths) >= D(".5")
    print("Score and debit", *cost.verify(counts, FROZEN))
    for kw in ({"rate": D(".99")}, {"thinning": D(".88")}, {"variance": D(200)}):
        print("Sensitivity", kw, round(cost.verify(counts, FROZEN, **kw)[0], 9))
    return slots


def planted_hits(folder, widths):
    """Force exact large-prime strikes in every lane, sign and cohort."""
    program = even.compile_binary(folder, "strip", "-DDUAL_SIGNS")
    tests = {}
    for a in (14, 15):
        y = (-2)**a
        for v, s in widths:
            p = y**4+s*y**3+v*y**2+1
            if not fmpz(p).is_prime():
                continue
            for lane in range(a%2, 16, 2):
                tests.setdefault((lane, s, (v+s)%3), (p, p-1+a-lane, v))
    assert len(tests) == 64
    lines = even.read_output(program, [f"{p} {first}" for p, first, _ in tests.values()])
    for ((lane, s, _), (p, first, v)), line in zip(tests.items(), lines, strict=True):
        prime, _, _, _, _, _, _, count, *codes = map(int, line.split())
        assert p == prime and count == len(codes)
        found = [(code >> 10, (code & 511)-239, 1 if code & 512 else -1) for code in codes]
        assert (lane, v, s) in found
        expected = []
        for i in range(16):
            y = pow(-2, first+i, p)
            for w, sign in widths:
                if (y**4+sign*y**3+w*y*y+1)%p == 0:
                    expected.append((i, w, sign))
        assert sorted(found) == sorted(expected)
    print("Exact injected controls, bit lengths", len(tests),
          sorted({p.bit_length() for p, _, _ in tests.values()}))


def sample_times(folder):
    program = even.compile_binary(folder, "dualtime")
    depths = [row[0] for row in FROZEN]
    ends = [row[1] for row in FROZEN]
    sample = even.reference.SMALL.copy()
    earlier = set()
    for seed in margin.SEEDS:
        earlier.update(even.draw(DEPTHS, seed))
    for seed in SEEDS:
        fresh = even.draw(depths, seed)[len(even.reference.SMALL):]
        assert earlier.isdisjoint(fresh) and set(sample).isdisjoint(fresh)
        sample.extend(fresh)
    data = [str(len(ends)), " ".join(map(str, ends)), *map(str, sample)]
    rows = []
    for line in even.read_output(program, data):
        tag, *values = line.split()
        p, trial, hits, scalar, whole, *splits = map(int, values)
        assert tag == "time" and len(splits) == len(ends) and min(scalar, whole, *splits) > 0
        rows.append((p, trial, hits, splits))
        if p in even.reference.SMALL:
            assert hits > 0
            print("Control prime and hits", p, hits)
    assert [(p, t) for p, t, _, _ in rows] == [
        (p, trial) for p in sample for trial in range(1 if p in even.reference.SMALL else 3)]
    times = [[splits[i] for p, _, _, splits in rows if p.bit_length() == depth]
             for i, depth in enumerate(depths)]
    assert all(len(sample) == 48 for sample in times)
    return times


def timing_price(times, charges, target):
    primary, fixed, slot = charges
    cpu = gpu = D(0)
    previous = overruns = 0
    for sample, (k, end, amount, _) in zip(times, FROZEN, strict=True):
        size = (end-previous)*q.BIN
        limit = 10000+CLOCK*size
        failures = sum(t > limit for t in sample)
        overruns += failures
        print("Depth, end, peak ratios, overruns", k, end,
              *(round(max(block)/limit, 6) for block in (sample[:24], sample[24:])), failures)
        setup, slope = cost.fifo.publication(k, D(max(sample))/size)
        cpu += setup+slope*(end-previous)
        gpu = max(gpu, cpu)+primary*amount*(4*q.last(end-1)-1)
        previous = end
    years = (gpu+fixed+slot*sum(row[2] for row in FROZEN))/q.YEAR
    print("Worst-price M4 and elapsed years", round(cpu/q.YEAR, 4), round(years, 4))
    print("Visits, overruns, timing gate", sum(map(len, times)), overruns, not overruns and years < target)


def rate_check(counts, plan):
    # Numerical sensitivity at the crossing of the exponential score.
    low, high = D(".98"), D(1)
    for _ in range(30):
        mid = (low+high)/2
        if cost.verify(counts, plan, rate=mid)[0] >= D(".5"):
            high = mid
        else:
            low = mid
    assert cost.verify(counts, plan, rate=low)[0] < D(".5") <= cost.verify(counts, plan, rate=high)[0]
    return high


def correlated_supply(counts, slots, new, target):
    # If the two cohort counts each have variance <= 100 times their own
    # mean, the variance of their sum is <= 200 times its mean by Cauchy.
    depths = [row[0] for row in FROZEN]
    ends = [row[1] for row in FROZEN]
    k, end, last, quota = FROZEN[-1]
    remaining = quota-sum(row[2] for row in FROZEN if row[0] == k)
    for thinning in (D(".90"), D(".88")):
        model = {"variance": D(200), "thinning": thinning}
        for extra in range(0, remaining+1, 512):
            plan = FROZEN[:-1]+[(k, end, last+extra, quota)]
            padded = slots[:-1]+[(last+extra, *slots[-1][1:])]
            with redirect_stdout(None):
                scores = [cost.verify(counts, plan, **model)[0]]
                scores.extend(even.score(padded, level, ends, depths, **model) for level in (17, 18))
            if min(scores) >= margin.TARGET:
                years = cost.calendar(plan, CLOCK, new)[0]
                assert abs(cost.forward(plan, CLOCK, new)-years) < D("1e-24")
                print("Dispersion 200, mean, extra slots, years, saving %, three scores", thinning,
                      extra, round(years, 4), round(100*(1-years/target), 6), *(round(s, 9) for s in scores))
                break
        else:
            print("No padding clears dispersion 200 at mean", thinning)


def price(counts, old, new):
    attempts = sum(row[2] for row in FROZEN)
    print("Old and new slots", sum(SLOTS), attempts)
    for ns in (D(".8"), CLOCK, D("1.8"), D(2)):
        ref = cost.calendar(OLD_PLAN, ns, old)
        current = cost.calendar(FROZEN, ns, new)
        for plan, prices, result in ((OLD_PLAN, old, ref), (FROZEN, new, current)):
            assert abs(result[0]-cost.forward(plan, ns, prices)) < D("1e-24")
        print("ns, old/new M4, old/new elapsed, new GPU years, saving %, speedup", ns,
              *(round(x, 6) for x in (ref[1], current[1], ref[0], current[0], current[2],
                                      100*(1-current[0]/ref[0]), ref[0]/current[0])))
    primary, fixed, slot = new
    target = cost.forward(OLD_PLAN, CLOCK, old)
    years, _, _, _, squares = cost.calendar(FROZEN, CLOCK, new)
    assert years < target
    budget = target*q.YEAR-fixed-attempts*slot
    limit = scan = D("Infinity")
    for (start, done), (unit, before) in zip(cost.releases(FROZEN, 0), cost.releases(FROZEN, 1),
                                              strict=True):
        assert done == before
        scan = min(scan, (budget-start-primary*(squares-done))/(unit-start))
        limit = min(limit, (budget-start-CLOCK*(unit-start))/(squares-done))
    assert abs(cost.forward(FROZEN, scan, new)-target) < D("1e-24")
    assert abs(cost.forward(FROZEN, CLOCK, (limit, fixed, slot))-target) < D("1e-24")
    print("Primary squares, break-even scan ns, extra us/square", squares,
          round(scan, 7), round((limit-primary)*10**6, 6))
    print("Minimum nominal rate fraction at frozen slot count", round(rate_check(counts, FROZEN), 9))

    # Sensitivity only. Keep the release boundaries fixed and fill the last quota.
    k, end, last, quota = FROZEN[-1]
    extra = quota-sum(amount for depth, _, amount, _ in FROZEN if depth == k)
    padded = FROZEN[:-1]+[(k, end, last+extra, quota)]
    print("Unused quota, years and rate fraction if filled", extra,
          round(cost.forward(padded, CLOCK, new), 6), round(rate_check(counts, padded), 9))

    # A release starves the device as soon as its scan needs more time
    # than the preceding primary squares buy after the first release.
    for plan, prices in ((OLD_PLAN, old), (FROZEN, new)):
        published = list(cost.releases(plan, CLOCK))
        initial = published[0][0]
        floor, binding = max(((arrival-initial)/done, i)
                             for i, (arrival, done) in enumerate(published, 1) if done)
        print("Releases, first bottleneck, ms per square", len(plan), binding, round(floor*1000, 8))
        square, fixed, slot = prices
        for factor in (D(".95"), D(".90"), D(".80"), D(".50")):
            elapsed = cost.forward(plan, CLOCK, (square*factor, fixed, slot))
            print("Square price fraction, years", factor, round(elapsed, 3))
        direct = square*(4*q.START-1)+slot
        print("Optimistic direct TF17 days for 3 and 4 including proof",
              *(round((fixed+attempts*direct)/86400, 4) for attempts in (3, 4)))
    return target


def main():
    with TemporaryDirectory(prefix="quartic-dual-") as tmp:
        folder = Path(tmp)
        widths, added_raw = physical()
        old, new = costs(added_raw)
        tables = census(folder, widths)
        counts = total(tables[2])
        assert select(counts, new) == FROZEN
        slots = validate_supply(widths, tables)
        target = price(counts, old, new)
        correlated_supply(counts, slots, new, target)
        planted_hits(folder, widths)
        timing_price(sample_times(folder), new, target)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    with localcontext() as context:
        context.prec = 48
        main()
