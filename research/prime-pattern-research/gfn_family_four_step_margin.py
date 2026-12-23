"""Exact arithmetic-price cutoffs for the shared even fourth-power screen."""
from argparse import ArgumentParser
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from math import ceil, floor
from pathlib import Path

from flint import arb, ctx

import gfn_family_four_mark_price as mark


primary, check = mark.primary, mark.check
order, square = primary.order, primary.square
decimal = mark.decimal
YEAR = primary.YEAR
LOW, HIGH = F(".99"), F("1.03")
TRIAL = F("1.009")
VISITS = F(230_686_116_240, 230_414_886_974)
SCREENS = {"panel": mark.ratio(mark.PANELS, 2), "width": mark.ratio(mark.WIDTHS, 2)}
TARGETS = {"reference": primary.LIMIT, "one_percent": primary.LIMIT*F(".99")}
OLD = {
    ("panel", D(1)): D("93304.936200"),
    ("width", D(1)): D("93424.748680"),
    ("panel", D(".99")): D("94230.596465"),
    ("width", D(".99")): D("94351.833788"),
}


def annual(ms):
    return round(decimal(ms/YEAR), 9)


def percent(factor):
    return round(decimal(100*(factor-1)), 12)


def costs(classes, samples, hazard, variance):
    """Certify one ordering of affine class charges across the whole interval."""
    credit = primary.reductions()
    original = primary.full_prices(classes, credit)
    slopes = {}
    for (b, s, top, n), (base, steps, size) in zip(classes, square.coefficients(classes),
                                                strict=True):
        assert n == size
        prior = 2*max(0, square.exit_cap(b, s)-13_959)
        slopes[b, top, s] = base-prior+steps*square.RATE
    assert len(slopes) == len(original) == 337
    for price, key, _ in original:
        b, top, s = key
        allowance = min(credit[k, s] for k in range(b, top//primary.SPAN+1))
        assert price == slopes[key]*primary.RATIO-allowance

    def at(factor):
        return [(price+(factor-primary.RATIO)*slopes[key], key, size)
                for price, key, size in original]

    budgets = []
    for factor in (LOW, HIGH):
        ranked = at(factor)
        gaps = [r[0]-l[0] for l,r in zip(ranked, ranked[1:])]
        print("Factor, minimum adjacent class gap ms", float(factor), float(min(gaps)))
        assert min(gaps) > 0
        budgets.append(order.budget(ranked, samples, hazard, variance, False))
    left, right = budgets
    assert left.floors == right.floors and left.loss == right.loss == 10
    assert 22*(-arb(27)).exp() < arb("1e-10")
    return order.Budget([p for p, _, _ in at(TRIAL)], left.floors, left.loss), original, slopes


@dataclass(frozen=True)
class Plan:
    tick: int
    jobs: int
    grants: int
    windows: int
    steps: F
    correction: F
    retry: F
    other: F
    late: F

    def bill(self, factor, screen):
        primary_ms = self.steps*factor + self.correction
        return 1000*ceil(primary_ms/1000) + self.other + factor*self.retry + screen*self.late

    def crossing(self, target, screen):
        # Drop rounding, then inspect the last whole second below that crossing
        # and the possible fractional second whose charge already rounds up.
        room = target-self.other-screen*self.late
        relaxed = (room-self.correction)/(self.steps+self.retry)
        seconds = floor((self.steps*relaxed+self.correction)/1000)
        boundary = (1000*seconds-self.correction)/self.steps
        interior = (room-1000*(seconds+1))/self.retry
        factor = max(boundary, interior)
        charged = self.bill(factor, screen)
        assert charged <= target and factor <= relaxed
        assert charged == target or (factor == boundary and charged+1000 >= target)
        return factor


def choices(raw, budget, original, slopes, fees):
    """Use the identical prefix floors at every step price. Round the sum once."""
    plans = []
    for tick, plan, previous, fixed, late in raw:
        n = plan.jobs
        assert previous < primary.twist.TARGET <= plan.score and plan.grants == primary.grants(n)
        assert primary.base_fees(n, plan.windows, fees) == (fixed, late)
        paid = 0
        steps = correction = F(0)
        for (price, key, _), stop in zip(original, budget.floors, strict=True):
            take = min(stop, n)-paid
            steps += take*slopes[key]
            correction += take*(price-primary.RATIO*slopes[key])
            paid += take
            if paid == n:
                break
        retry = square.PREMIUM*plan.grants*primary.SPAN*square.menu.MIXED
        assert paid == n and steps > 0 and retry > 0
        plans.append(Plan(tick, n, plan.grants, plan.windows, steps, correction, retry,
                          fixed+order.SORT-retry, late))
    assert len(plans) == 49
    return plans


def independent(paths):
    """Rebuild the same inventory, class fees and prefix allocation in Decimal."""
    counts, hits = check.audit.census(paths[0], paths[1:])
    assert [sample.total() for sample in hits] == [17_584, 17_518]
    hazard = max(check.audit.exposure(h.total())[0] for h in hits)
    ratio = decimal(primary.RATIO)
    ranked = check.ranked_classes(counts, ratio)
    batches, loss = check.audit.packing(ranked, counts, hits, hazard,
                                        check.audit.variance_rate(), True)
    assert loss == 10
    keys = [key for _, key in ranked]

    def funding(factor):
        current = check.ranked_classes(counts, decimal(factor))
        assert [key for _, key in current] == keys
        return check.prefix_price([(v, n) for (v, _), (_, n) in zip(current, batches, strict=True)])

    return funding


def compare(plans, funding, label, density):
    screen = SCREENS[label]
    print("Scenario, relative yield, screen ratio, raw window and batch setup ms",
          label, density, decimal(screen), decimal(screen)*1000*square.menu.SCREEN_SECONDS,
          decimal(screen)*1000*square.menu.BATCH_SECONDS)

    def replay(factor):
        funded = funding(factor)
        prices = []
        for p in plans:
            cost = p.bill(factor, screen)
            other = check.quote(p.windows, decimal(screen), decimal(factor), funded)(p.jobs)
            assert abs(decimal(cost)-other) < D("1e-25")
            prices.append((cost, p))
        return min(prices, key=lambda pair: pair[0])

    for factor in (primary.RATIO, TRIAL, VISITS):
        cost, plan = replay(factor)
        if factor == primary.RATIO:
            assert round(decimal(cost/YEAR), 6) == OLD[label, density]
        print("Premium %, bits, jobs, grants, years, saving %, speedup",
              percent(factor), plan.tick/16, plan.jobs, plan.grants, annual(cost),
              -percent(cost/primary.LIMIT), round(decimal(primary.LIMIT/cost), 10))
    for name, target in TARGETS.items():
        factor, p = max(((p.crossing(target, screen), p) for p in plans), key=lambda x: x[0])
        delta = F(1, 10**15)
        assert LOW < factor-delta < factor+delta < HIGH
        assert replay(factor-delta)[0] < target < replay(factor+delta)[0]
        assert min(p2.bill(factor, screen) for p2 in plans) == p.bill(factor, screen)
        print(name, "premium %, bits, windows, jobs, slack ms, mixed/plain/raw ms",
              percent(factor), p.tick/16, p.windows, p.jobs,
              round(float(target-p.bill(factor, screen)), 6),
              *(round(decimal(factor*r), 9) for r in
                (square.RATE, square.menu.PLAIN_K, square.menu.MIXED)))


def yield_limit(plans, budget, fees, funding, label):
    """Invert each full bill at a fixed 0.90% step premium and either target."""
    seconds = primary.charged(budget)
    funded = funding(TRIAL)
    screen = SCREENS[label]
    for name, target in TARGETS.items():
        points = []
        for p in plans:
            def cost(n):
                fixed, late = primary.base_fees(n, p.windows, fees)
                retry = square.PREMIUM*primary.grants(n)*primary.SPAN*square.menu.MIXED
                return fixed+screen*late+(TRIAL-1)*retry+1000*seconds(n)+order.SORT

            low, high = 1_400_000, square.CAP
            assert cost(low) <= target < cost(high)
            while high-low > 1:
                mid = (low+high)//2
                if cost(mid) <= target:
                    low = mid
                else:
                    high = mid
            verify = check.quote(p.windows, decimal(screen), decimal(TRIAL), funded)
            assert verify(low) <= decimal(target) < verify(low+1)
            assert cost(low) <= target < cost(low+1)
            points.append((primary.threshold(low, p.windows, budget.loss), p.tick, p.windows, low))
        density, tick, w, n = min(points)
        lower, upper = check.threshold(w, n, budget.loss)
        assert lower <= density <= upper+D("2e-18")
        print(label, name, "yield loss %, bits, funded jobs at 0.90%",
              round(100*(1-density), 12), tick/16, n)


def run(paths):
    assert tuple(SCREENS.values()) == (F("1.1005743"), F("1.1880153"))
    classes, samples, hazard, variance, fees = order.prepare(paths)
    budget, original, slopes = costs(classes, samples, hazard, variance)
    funding = independent(paths)
    for density in (D(1), D(".99")):
        raw = order.plans(density, budget.loss, fees)
        mark.confirm_quotas(funding(primary.RATIO), budget.loss, decimal(primary.RATIO), density, raw)
        plans = choices(raw, budget, original, slopes, fees)
        for label in SCREENS:
            compare(plans, funding, label, density)
            if density == 1:
                yield_limit(plans, budget, fees, funding, label)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable price and reliability checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("paths", nargs=3, type=Path, help="40-bit live z and both compatible rank files")
    with ctx.workprec(224), localcontext() as context:
        context.prec = 65
        run(parser.parse_args().paths)
