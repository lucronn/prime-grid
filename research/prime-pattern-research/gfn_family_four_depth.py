"""Invert the all-in tariff of deeper fourth-power screens on the existing public census."""

from argparse import ArgumentParser
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from hashlib import sha256
from math import ceil
from pathlib import Path
from struct import pack

from flint import arb, ctx

import gfn_family_four_step_margin as margin
from gfn_family_square_sign import interval_bound

primary, check, order = margin.primary, margin.check, margin.order
square, twist = primary.square, primary.twist
decimal, annual = margin.decimal, margin.annual
FIRST, LAST = 85 * 16, 96 * 16
EARLY = square.menu.EARLY
BASE_WINDOWS = 1 << 39
TARGET = primary.LIMIT * F(95, 100)
WIDTH = margin.SCREENS["width"]
RAW_MS = 1000 * F(square.menu.SCREEN_SECONDS) * WIDTH
SETUP_MS = 1000 * F(square.menu.BATCH_SECONDS) * WIDTH
RESERVE = F(25, 16)
RATES = (primary.RATIO, margin.TRIAL, F(1))
YIELDS = (D(1), D(".99"))
LOSS = 10


def windows_at(tick):
    power = 1 << (tick - 46*16)
    windows = check.audit.root(power-1, 16) + 1
    assert (windows-1)**16 < power <= windows**16
    return windows


def transfer(tick, windows):
    """Use the same conservative rational tail multiplier at every prefix."""
    if tick == FIRST:
        assert windows == BASE_WINDOWS
        return F(1)
    cutoff = windows << 46
    error = interval_bound(1 << 85, 4*twist.N) + interval_bound(cutoff, 4*twist.N)
    depth = arb(cutoff).log() / arb(2).log()
    scale = F(4999*FIRST, 5000*tick)
    assert error < arb("0.000154")
    assert abs(depth - arb(tick)/16) < arb("1e-10")
    assert order.ball(scale) < 85 * (-error).exp() / depth
    return scale


def screen(windows):
    later = windows - EARLY
    return later * RAW_MS * RESERVE + ((later+63)//64) * SETUP_MS


def independent_prices(paths, rates):
    """Recover both the class prices and the 85-bit prefix counts in Decimal."""
    counts, samples = check.audit.census(paths[0], paths[1:])
    hazard = max(check.audit.exposure(sample.total())[0] for sample in samples)
    variance = check.audit.variance_rate()
    tables = {}
    for rate in rates:
        ranked = check.ranked_classes(counts, decimal(rate))
        batches, loss = check.audit.packing(ranked, counts, samples, hazard, variance, True)
        assert loss == LOSS
        tables[rate] = (ranked, batches)
    return tables


@dataclass
class Tariff:
    rate: F
    prices: list
    floors: list
    batches: list

    def verify(self, tick, jobs, windows, fixed):
        """Rebuild the funded bill by summing incremental capacities in Decimal."""
        def funded(n):
            assert n == jobs
            charged = D(0)
            total = paid = 0
            for price, size in self.batches:
                total += size
                stop = total if tick <= FIRST else total*4999*FIRST//(5000*tick)
                take = min(n, stop) - paid
                assert take >= 0
                charged += price*take
                paid += take
                if paid == n:
                    break
            assert paid == n
            return ceil(charged/1000)

        for factor in (F(0), WIDTH):
            bill = check.quote(windows, decimal(factor), decimal(self.rate), funded)(jobs)
            expected = fixed if not factor else fixed + screen(windows)
            assert abs(bill - decimal(expected)) < D("1e-25")

    def price(self, tick, plan, floors, fees):
        overhead, late = primary.base_fees(plan.jobs, plan.windows, fees)
        assert WIDTH*late == screen(plan.windows)
        retry = square.PREMIUM * plan.grants * primary.SPAN * square.menu.MIXED
        cost = order.Budget(self.prices, floors, LOSS).charge(plan.jobs)
        cost += overhead + (self.rate-1)*retry
        self.verify(tick, plan.jobs, plan.windows, cost)
        return cost


def tables(paths):
    classes, samples, hazard, variance, fees = order.prepare(paths)
    budget, original, slopes = margin.costs(classes, samples, hazard, variance)
    rebuilt = independent_prices(paths, RATES)
    assert len(original) == len(budget.floors) == 337 and budget.loss == LOSS
    assert budget.floors[-1] == 1_844_326
    population = sum(n for _, _, n in original)
    assert population == 4_093_353
    result = []
    for rate in RATES:
        ranked, batches = rebuilt[rate]
        prices = []
        packing = arb(0)
        count = floor = 0
        for row, end, other, batch in zip(original, budget.floors, ranked, batches, strict=True):
            charge, key, size = row
            price = charge + (rate-primary.RATIO)*slopes[key]
            assert key == other[1] and abs(decimal(price)-other[0]) < D("1e-45")
            floor += batch[1]
            assert floor == end
            if prices:
                assert prices[-1] < price
                packing += order.ball((price-prices[-1])/(2*prices[0]))*order.ball(variance*count).sqrt()
            count += size
            prices.append(price)
        assert packing < arb("3.41")
        print("Common step ratio and packing", float(rate), packing.str(12))
        result.append(Tariff(rate, prices, budget.floors, batches))
    assert variance < F("0.874092629")
    return result, fees, variance*population


def quotas(windows, cap, density):
    plan, previous = twist.crossing(windows, density, D(LOSS))
    jobs = plan.jobs
    assert 0 < jobs <= cap and plan.grants == check.retry_count(jobs)
    assert previous < twist.TARGET <= plan.score
    if density == 1:
        n, grants, before, after = check.audit.quota(windows, LOSS)
        assert (jobs, plan.grants) == (n, grants)
        assert abs(before-previous) < D("1e-36") and abs(after-plan.score) < D("1e-36")
    else:
        assert check.threshold(windows, jobs, LOSS)[1] <= density
        assert check.threshold(windows, jobs-1, LOSS)[0] > density
    return plan


@dataclass(frozen=True)
class Offer:
    tick: int
    jobs: int
    grants: int
    windows: int
    fixed: F

    def allowance(self):
        return (TARGET-self.fixed)/(self.windows-EARLY)

    def ratio(self, target=TARGET):
        return (target-self.fixed)/screen(self.windows)

    def extension(self):
        return (TARGET-self.fixed-screen(BASE_WINDOWS))/(screen(self.windows)-screen(BASE_WINDOWS))

    def setup_only(self):
        return self.fixed + ((self.windows-EARLY+63)//64)*SETUP_MS


def report(rate, density, rows):
    assert len(rows) == LAST-FIRST+1
    if rate == primary.RATIO and density == 1:
        assert round(decimal(rows[0].fixed/primary.YEAR), 6) == D("91200.385025")
    winner = max(rows, key=Offer.ratio)
    extra = max(rows[1:], key=Offer.extension)
    setup = min(rows, key=Offer.setup_only)
    first = next(row for row in rows if row.fixed <= TARGET)
    assert winner.ratio() > 0 and extra.extension() > 0
    assert winner.fixed + screen(winner.windows)*winner.ratio() == TARGET
    paid = screen(BASE_WINDOWS)
    assert extra.fixed + paid + (screen(extra.windows)-paid)*extra.extension() == TARGET
    print("Rate, yield, free at 85 years, first depth at target",
          float(rate), density, annual(rows[0].fixed), first.tick/16)
    print("Joint: depth, windows, jobs, grants, years before late, loaded ms, speedup, raw ms, setup ms",
          winner.tick/16, winner.windows, winner.jobs, winner.grants, annual(winner.fixed),
          *(round(float(v), 9) for v in (winner.allowance(), 1/winner.ratio(),
                                        RAW_MS*winner.ratio(), SETUP_MS*winner.ratio())))
    print("Additional: depth, jobs, speedup, raw ms. Setup-only: depth, years",
          extra.tick/16, extra.jobs, round(float(1/extra.extension()), 9),
          round(float(RAW_MS*extra.extension()), 9), setup.tick/16, annual(setup.setup_only()))
    if rate == primary.RATIO:
        for row in rows:
            if abs(row.tick-winner.tick) <= 1 or row.tick in (FIRST, LAST):
                print("Depth, jobs, years before late, loaded ms",
                      row.tick/16, row.jobs, annual(row.fixed), round(float(row.allowance()), 9))


def frontier(tariff, fees, density, deeper):
    """Compare smaller campaign targets on the old and extended depth grids."""
    shallow = []
    for tick, plan, _, _, _ in order.plans(density, LOSS, fees):
        fixed = tariff.price(tick, plan, tariff.floors, fees)
        shallow.append(Offer(tick, plan.jobs, plan.grants, plan.windows, fixed))
    assert len(shallow) == 49 and shallow[-1] == deeper[0]
    rows = shallow[:-1]+deeper
    reference = min(row.fixed + screen(row.windows) for row in shallow)
    assert round(decimal(reference/primary.YEAR), 6) == margin.OLD["width", density]
    for saving in (1, 2, 3, 4, 5, 10):
        target = primary.LIMIT*F(100-saving, 100)
        old = max(shallow, key=lambda row: row.ratio(target))
        best = max(rows, key=lambda row: row.ratio(target))
        assert best.fixed+screen(best.windows)*best.ratio(target) == target
        print("Yield, % goal, old bits, old ratio, best bits, best speedup",
              density, saving, old.tick/16, round(float(old.ratio(target)), 9),
              best.tick/16, round(float(1/best.ratio(target)), 9))
        if saving == 1:
            def raw(row):
                return (target-row.setup_only())/((row.windows-EARLY)*RESERVE)

            for name, domain in (("current", shallow), ("extended", rows)):
                row = max(domain, key=raw)
                print(name, "fixed setup, bits, jobs, raw ms, raw acceleration",
                      row.tick/16, row.jobs, float(raw(row)), float(RAW_MS/raw(row)))


def run(paths):
    tariffs, fees, total_variance = tables(paths)
    digest = sha256()
    points = {(t.rate, y): [] for t in tariffs for y in YIELDS}
    headroom, worst, gap = 10**8, F(0), 10**8
    for tick in range(FIRST, LAST+1):
        windows = windows_at(tick)
        scale = transfer(tick, windows)
        cap = ceil(F(1_600_000*FIRST, tick))
        floors = [n*scale.numerator//scale.denominator for n in tariffs[0].floors]
        assert cap < floors[-1]
        shortage = total_variance/(4*(floors[-1]-cap))
        assert ceil(shortage + 1 + F("3.41")) <= LOSS
        headroom = min(headroom, floors[-1]-cap)
        worst = max(worst, shortage)
        if tick % 16 == 0:
            print("Depth, mean floor, cap, expected shortage",
                  tick//16, floors[-1], cap, round(float(shortage), 9))
        for density in YIELDS:
            plan = quotas(windows, cap, density)
            gap = min(gap, cap-plan.jobs)
            for t in tariffs:
                fixed = t.price(tick, plan, floors, fees)
                row = Offer(tick, plan.jobs, plan.grants, windows, fixed)
                points[t.rate, density].append(row)
                digest.update(pack("<5Q", tick, windows, plan.jobs, plan.grants, ceil(fixed)))
    print("Min mean minus cap, max shortage, min unused quota, SHA256",
          headroom, float(worst), gap, digest.hexdigest())
    print("Target years, raw, setup, amortized charge per late window ms",
          annual(TARGET), float(RAW_MS), float(SETUP_MS), float(RESERVE*RAW_MS + SETUP_MS/64))
    for key, rows in points.items():
        report(*key, rows)
    assert tariffs[0].rate == primary.RATIO
    for density in YIELDS:
        frontier(tariffs[0], fees, density, points[primary.RATIO, density])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the price checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("paths", nargs=3, type=Path, help="Live 40-bit z and both rank files")
    with localcontext() as context, ctx.workprec(224):
        context.prec = 65
        run(parser.parse_args().paths)
