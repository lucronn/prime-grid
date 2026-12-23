"""Reprice both prime searches by window exposure and four arithmetic rates."""

from argparse import ArgumentParser
from bisect import bisect_right
from collections import Counter, defaultdict
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from hashlib import sha256
from itertools import accumulate, product
import json
from math import floor
from pathlib import Path

from flint import arb, ctx

import gfn_family_four_depth as depth
import gfn_family_four_joint_check as independent

primary, order, square = depth.primary, depth.order, depth.square
annual, decimal = depth.annual, depth.decimal
BASE_MS = 1000 * F(square.menu.SCREEN_SECONDS)
BASE_SETUP = 1000 * F(square.menu.BATCH_SECONDS)
OLD = primary.RATIO
MIXED_TRIAL = (F("1.007"), OLD, OLD, OLD)
WIDE = F(434_399, 657_836)
CAP = 1_620_000
LOW, HIGH = F(".99"), F("1.03")

# Window index k >> 22. The 83-bit samples straddle a 1:3 split.
EDGES = [1 << j for j in range(26, 39)] + [5 << 36, 1 << 39]
UNIFORM = (BASE_MS,) * (len(EDGES)-1)
RECEIPTS = (
    ("fingerprint-0", "84ec4bf36e7a41a3aaa3a6f4314124e0", 1,
     "0681aaefa41801bc10cbaf1f284fafefb3574c5ab9b5ba04091a7ca257b0ea4d"),
    ("fingerprint-1", "360beb09240b449cabe1e42d01890e9c", 1,
     "4b6981a566d6dde0bdbb8160e7b8ffe8b417a89dc4492106549fc304e50c0d67"),
    ("scaled-3", "0efd7c5055f64d2caf749927f289769d", 0,
     "946edd95845964d74c1ac4212607a4a903ef3cd826ceaba923d0da2b88dd39b0"),
)


def timed(windows, rates):
    assert EDGES[0] == depth.EARLY < windows <= EDGES[-1]
    counts = [max(0, min(windows, end)-start) for start, end in zip(EDGES, EDGES[1:])]
    assert sum(counts) == windows-depth.EARLY
    return sum(n*r for n, r in zip(counts, rates, strict=True))


def receipts(root):
    """Read only the scored incumbent arms from the pinned, previously verified runs."""
    all_starts = set()
    panels, warmups = [], []
    windows = square.menu.WINDOWS
    for name, attempt, arm, digest in RECEIPTS:
        report = root / ("cuda-gfn-discovery-"+name) / attempt / "report.json"
        data = report.read_bytes()
        assert sha256(data).hexdigest() == digest
        lines = json.loads(data)["trial"].splitlines()
        setup, = [1000*F(line.split()[1]) for line in lines if line.startswith("SETUP ")]
        assert 0 < setup <= BASE_SETUP
        samples = defaultdict(list)
        starts = Counter()
        warm = []
        for line in lines:
            if not line.startswith("TRIAL "):
                continue
            row = line.split()
            bits, start, length, which = map(int, row[1:5])
            if length != 1 << 22 or which != arm:
                continue
            ms = 1000*F(row[12])
            assert ms > 0 and int(row[8]) == 0
            if start == 3 << 57:
                warm.append(ms)
                continue
            index, remainder = divmod(start, length)
            assert remainder == 0 and depth.EARLY <= index < windows
            assert bits == start.bit_length()+22
            samples[bisect_right(EDGES, index)-1].append(ms)
            starts[index] += 1
        assert len(warm) == 1 and len(starts) == 16 and set(starts.values()) == {2}
        assert all_starts.isdisjoint(starts)
        all_starts.update(starts)
        warmups.extend(warm)
        groups = [samples[i] for i in range(len(UNIFORM))]
        assert [len(group) for group in groups] == [2]*10 + [4, 4, 2, 2]
        means = tuple(sum(group)/len(group) for group in groups)
        peaks = tuple(map(max, groups))
        panels.append(peaks)
        print(name, "setup, warmup, peak, weighted mean and weighted peaks ms",
              *(round(float(x), 9) for x in (setup, warm[0], max(peaks),
                timed(windows, means)/(windows-depth.EARLY),
                timed(windows, peaks)/(windows-depth.EARLY))))
    train = tuple(map(max, zip(*panels[:2], strict=True)))
    comparison = panels[-1]
    print("Third run strata above first two peaks",
          sum(p > t for p, t in zip(comparison, train, strict=True)))
    peaks = tuple(map(max, zip(train, comparison, strict=True)))
    assert max(train) == BASE_MS and peaks == train
    assert round(decimal(timed(windows, peaks)/(windows-depth.EARLY)), 9) == D("61.055570659")
    print("Peak ms by stratum", *map(float, peaks))
    return peaks, max(warmups)


@dataclass(frozen=True)
class Screen:
    label: str
    rates: tuple
    scale: F
    group: int = 64
    warmup: F = F(0)

    def charge(self, windows, proposal=True):
        groups = (windows-depth.EARLY+self.group-1)//self.group
        setup = depth.SETUP_MS if proposal else BASE_SETUP
        ratio = self.scale if proposal else 1
        return timed(windows, self.rates)*ratio*depth.RESERVE + groups*(setup+self.warmup)

    def reference(self):
        w = square.menu.WINDOWS
        original = depth.screen(w)/depth.WIDTH
        return primary.LIMIT + self.charge(w, False) - original


@dataclass(frozen=True)
class ClassFee:
    mixed: F
    plain: F
    raw_mixed: F
    raw_plain: F
    credit: F

    def price(self, rates):
        m, p, rm, rp = rates
        return self.mixed*m + self.plain*p + self.raw_mixed*rm + self.raw_plain*rp - self.credit


def classes_at_price(original, slopes):
    result = []
    for price, key, _ in original:
        b, top, s = key
        mixed = (b-2*s)*square.M
        plain = (2*s-1)*square.P
        suffix = s*square.N-1
        row = ClassFee(mixed*square.RATE, plain*square.menu.PLAIN_K,
                       (top-suffix-mixed)*square.menu.MIXED, (suffix-plain)*square.menu.PLAIN,
                       slopes[key]*OLD-price)
        assert min(row.mixed, row.plain, row.raw_mixed, row.raw_plain, row.credit) > 0
        assert row.price((OLD,)*4) == price
        result.append(row)
    return result


def certify(rows, original, floors, variance):
    """Uniform packing bound via summation by parts and a convex majorant."""
    counts = list(accumulate(n for _, _, n in original))
    assert counts[-1] == 4_093_353 and floors[-1] == 1_844_326
    shortage = order.ball(variance*counts[-1]/(4*(floors[-1]-CAP)))
    weights = [arb(0)]
    for size, stop in zip(counts[:-1], floors[:-1], strict=True):
        slack = max(0, stop-CAP)
        weights.append((order.ball(variance*size) + slack**2).sqrt()-slack)
    weights.append(arb(0))
    delta = [a-b for a, b in zip(weights, weights[1:])]
    assert all(d > 0 or d < 0 for d in delta)
    # A fixed earlier class is a lower bound on the prefix maximum at any price.
    anchor = [row.price((LOW, HIGH, HIGH, HIGH)) for row in rows]
    owners = list(accumulate(range(len(rows)), lambda i, j: i if anchor[i] >= anchor[j] else j))
    worst = 0
    for factors in product((LOW, HIGH), repeat=4):
        fees = [row.price(factors) for row in rows]
        caps = accumulate(fees, max)
        numerator = arb(0)
        for d, owner, upper in zip(delta, owners, caps, strict=True):
            price = fees[owner] if d < 0 else upper
            numerator += d*order.ball(price)
        total = 1 + shortage + numerator/(2*order.ball(fees[0]))
        assert total < depth.LOSS
        worst = max(worst, float(total))
    print("Uniform debit over four rates at cap", CAP, round(worst, 10))


def exposure_caps(original, samples, hazard):
    """Round each cumulative negative log survival bound upward to dyadic units."""
    totals = [sample.total() for sample in samples]
    radii = [(arb(27)/(2*n)).sqrt() for n in totals]
    hits = [0]*len(samples)
    scale = order.ball(hazard)*sum(size for _, _, size in original)*(1 << 80)
    caps = []
    for _, key, _ in original:
        fraction = arb(0)
        for j, sample in enumerate(samples):
            hits[j] += sample[key]
            fraction = max(fraction, arb(hits[j])/totals[j]+radii[j])
        caps.append(int((scale*min(arb(1), fraction)).ceil().unique_fmpz()))
    assert hits == totals and caps == sorted(caps)
    return caps


def survivor_floor(included, caps):
    """Lower convex hull of (selected cells so far, maximum old exposure)."""
    hull = [(0, 0)]
    count = 0
    for cells, bound in zip(included, caps, strict=True):
        if not cells:
            continue
        count += cells
        while len(hull) > 1:
            x, y = hull[-2]
            u, v = hull[-1]
            if (v-y)*(count-u) < (bound-v)*(u-x):
                break
            hull.pop()
        hull.append((count, bound))
    estimate = arb(0)
    for (x, y), (u, v) in zip(hull, hull[1:]):
        slope = arb(v-y)/((u-x) << 80)
        estimate += (u-x)*(-slope).exp()
    return int(estimate.floor().unique_fmpz())


def reorder(rows, original, samples, hazard, variance, paths):
    caps = exposure_caps(original, samples, hazard)
    prices = [row.price(MIXED_TRIAL) for row in rows]
    assert len(set(prices)) == len(rows)
    indices = sorted(range(len(rows)), key=prices.__getitem__)
    included = [0]*len(rows)
    floors = []
    ordered = [prices[i] for i in indices]
    population = previous = 0
    packing = arb(0)
    for j, i in enumerate(indices):
        included[i] = original[i][2]
        current = max(previous, survivor_floor(included, caps))
        if j:
            slack = max(0, previous-CAP)
            weight = (order.ball(variance*population)+slack**2).sqrt()-slack
            packing += weight*order.ball((ordered[j]-ordered[j-1])/(2*ordered[0]))
        population += included[i]
        floors.append(current)
        previous = current
    assert floors[-1] >= 1_844_326
    shortage = order.ball(variance*population/(4*(floors[-1]-CAP)))
    assert 1+shortage+packing < depth.LOSS
    keys, rebuilt, funded = independent.verify_order(paths)
    assert keys == [original[i][1] for i in indices] and rebuilt == floors
    print("Reordered classes, floor, packing, total debit", len(keys), floors[-1],
          float(packing), float(1+shortage+packing))
    return primary.charged(order.Budget(ordered, floors, depth.LOSS)), funded


def schedules(paths):
    classes, samples, hazard, variance, fees = order.prepare(paths)
    budget, original, slopes = depth.margin.costs(classes, samples, hazard, variance)
    rows = classes_at_price(original, slopes)
    certify(rows, original, budget.floors, variance)
    cases = {}
    for density in depth.YIELDS:
        plans = order.plans(density, depth.LOSS, fees)
        assert len(plans) == 49
        for tick, plan, before, fixed, late in plans:
            assert plan.windows == depth.windows_at(tick)
            assert before < depth.twist.TARGET <= plan.score
            assert depth.quotas(plan.windows, CAP, density) == plan
            assert (fixed, late) == primary.base_fees(plan.jobs, plan.windows, fees)
            assert depth.WIDTH*late == depth.screen(plan.windows)
        cases[density] = plans
    reordered = reorder(rows, original, samples, hazard, variance, paths)
    return rows, budget.floors, cases, reordered


def budget_curve(rows, floors, factors):
    mixed, plain, raw_m, raw_p = factors
    assert LOW <= min(factors) <= max(factors) <= HIGH
    assert square.menu.MIXED*raw_m >= square.RATE*mixed
    assert square.menu.PLAIN*raw_p >= square.menu.PLAIN_K*plain
    charges = [row.price(factors) for row in rows]
    capped = list(accumulate(charges, max))
    seconds = primary.charged(order.Budget(capped, floors, depth.LOSS))
    retry = max(square.menu.MIXED*raw_m, square.menu.PLAIN*raw_p)
    adjustment = square.PREMIUM*primary.SPAN*(retry-square.menu.MIXED)
    return seconds, adjustment


def compare(rows, floors, cases, quote, screen, factors, reordered=None):
    seconds, adjustment = budget_curve(rows, floors, factors)
    if reordered:
        assert factors == MIXED_TRIAL
        new_seconds, funded = reordered
    results = []
    for tick, plan, _, fixed, _ in cases:
        late = screen.charge(plan.windows)
        price = fixed + adjustment*plan.grants + order.SORT + 1000*seconds(plan.jobs) + late
        rebuilt = quote(plan.jobs, plan.windows, tuple(map(decimal, factors)), decimal(late))
        assert abs(decimal(price)-rebuilt) < D("1e-25")
        if reordered:
            new = new_seconds(plan.jobs)
            assert new == funded(plan.jobs)
            price += 1000*(new-seconds(plan.jobs))
        results.append((price, tick, plan.jobs, plan.grants))
    return min(results)


def mixed_limit(rows, floors, cases, screen, target):
    """Each active sum gives an affine lower bound on the convex primary bill."""
    limits = []
    for tick, plan, _, fixed, _ in cases:
        retry = square.PREMIUM*plan.grants*primary.SPAN*square.menu.MIXED*(OLD-1)
        room = target-fixed-retry-order.SORT-screen.charge(plan.windows)
        limits.append((plan.jobs, 1000*floor(room/1000), tick))
    # The active line may change when its crossing is evaluated. Iterate to
    # an exact fixed point of the global upper bound over the 49 schedules.
    trial = HIGH
    intercepts = [row.price((F(0), OLD, OLD, OLD)) for row in rows]
    for _ in range(len(rows)):
        slope = offset = F(0)
        paid = 0
        peak = F(-1)
        lines = []
        for row, intercept, stop in zip(rows, intercepts, floors, strict=True):
            current = row.mixed*trial + intercept
            if current > peak:
                peak = current
                unit, extra = row.mixed, intercept
            lines.append((slope, offset, paid, unit, extra))
            slope += unit*(stop-paid)
            offset += extra*(stop-paid)
            paid = stop
        offers = []
        for jobs, room, tick in limits:
            slope, offset, paid, unit, extra = lines[bisect_right(floors, jobs)]
            offers.append(((room-offset-extra*(jobs-paid))/(slope+unit*(jobs-paid)), tick))
        bound, winner = max(offers)
        if bound == trial:
            return bound, winner
        assert LOW < bound < trial
        trial = bound
    raise AssertionError("Mixed price envelope did not converge")


def run(paths, root):
    peaks, warm = receipts(root)
    rows, floors, schedules_by_yield, reordered = schedules(paths)
    quote = independent.build(paths)
    screens = (
        Screen("portable", UNIFORM, depth.WIDTH),
        Screen("wide", UNIFORM, WIDE),
        Screen("strata", peaks, WIDE),
        Screen("warm", peaks, WIDE, warmup=warm),
        Screen("short", peaks, WIDE, group=32, warmup=warm),
    )
    assert screens[0].reference() == screens[1].reference() == primary.LIMIT
    assert screens[0].charge(1 << 39) == depth.screen(1 << 39)
    tests = {"old": (OLD,)*4, "common": (depth.margin.TRIAL,)*4, "mixed": MIXED_TRIAL}
    for screen in screens:
        baseline = screen.reference()
        target = baseline*F(99, 100)
        print("Screen, B, target, proposal 85 raw ms", screen.label, annual(baseline),
              annual(target), float(timed(1 << 39, screen.rates)*screen.scale/((1 << 39)-depth.EARLY)))
        for density, cases in schedules_by_yield.items():
            def best(factors):
                return compare(rows, floors, cases, quote, screen, factors)

            for label, factors in tests.items():
                cost, tick, jobs, grants = best(factors)
                if screen.label == "portable" and label == "old":
                    assert round(annual(cost), 6) == depth.margin.OLD["width", density]
                if screen.label == "wide" and label == "old":
                    published = D("92579.605408") if density == 1 else D("93499.861449")
                    assert round(annual(cost), 6) == published
                print("Yield, tariff, bits, jobs, grants, years, saving %, speedup", density,
                      label, tick/16, jobs, grants, annual(cost),
                      round(float(100*(1-cost/baseline)), 8), round(float(baseline/cost), 9))
            cost, tick, jobs, grants = compare(rows, floors, cases, quote, screen,
                                              MIXED_TRIAL, reordered)
            print("Reordered yield, bits, jobs, years, saving %, speedup, margin years",
                  density, tick/16, jobs, annual(cost), round(float(100*(1-cost/baseline)), 8),
                  round(float(baseline/cost), 9), annual(target-cost))
            if screen.label == "short" and density == D(".99"):
                # The last margin is small enough for a few microseconds to matter.
                assert cost < target
                for us in (2, 3):
                    bumped = tuple(rate+F(us, 1000)/screen.scale for rate in screen.rates)
                    extra = Screen("overhead", bumped, screen.scale, screen.group, screen.warmup)
                    stressed = compare(rows, floors, cases, quote, extra, MIXED_TRIAL, reordered)
                    assert (stressed[0] < target) == (us == 2)
                    print("Proposal-only overhead us and remaining years", us, annual(target-stressed[0]))
            limit, winner = mixed_limit(rows, floors, cases, screen, target)
            # Cross-check the two sides without a Decimal tie at a whole second.
            eps = F(1, 10**14)
            left = best((limit-eps, OLD, OLD, OLD))
            right = best((limit+eps, OLD, OLD, OLD))
            assert left[0] <= target < right[0] and left[1] == winner
            print("Yield, limiting premium %, mixed ms, bits, target slack ms",
                  density, depth.margin.percent(limit), round(decimal(limit*square.RATE), 12),
                  winner/16, round(float(target-left[0]), 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("paths", type=Path, nargs=3, help="40-bit live z, ranks, check-ranks")
    parser.add_argument("race", type=Path, help="Published race directory with the three T4 reports")
    args = parser.parse_args()
    with localcontext() as context, ctx.workprec(224):
        context.prec = 70
        run(args.paths, args.race)
