"""Reprice eligible primary mixed steps on the frozen fourth-power screen."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from hashlib import sha256
from itertools import accumulate
from pathlib import Path

from flint import ctx
import numpy as np

import gfn_family_four_screen_limit as screen

pricing, order, margin = screen.pricing, screen.order, screen.margin
check, primary, decimal = screen.check, screen.primary, screen.decimal
RATE, COMBINED = screen.RATE, screen.COMBINED
STEP = RATE*primary.square.RATE
MAX_PPM = 40_000


def compare(p, targets, rows, slopes, n, floors, variance, fees):
    """Use a nondecreasing upper price at the original certified prefix boundaries."""
    control = p.bill(COMBINED)
    windows = screen.depth.windows_at(p.tick)
    counts = {key: int(size) for (_, key, _), size in zip(rows, n, strict=True)}
    ranked = check.ranked_classes(counts, decimal(RATE))
    assert [key for _, key in ranked] == list(counts)
    original = [price+(RATE-primary.RATIO)*slopes[key] for price, key, _ in rows]
    steps = [(b-2*s)*primary.square.M for b, _, s in counts]
    assert primary.square.M == 1_047_024 and min(steps) > 0
    stops = floors.tolist()
    sizes = np.diff(floors, prepend=0).tolist()
    assert min(sizes) >= 0 and stops[-1] > p.jobs
    jobs = np.diff(np.minimum(floors, p.jobs), prepend=0).tolist()
    total = sum(size*m for size, m in zip(jobs, steps, strict=True))
    assert sum(jobs) == p.jobs
    model, _ = screen.arithmetic_plan(p, rows, slopes, n, floors, variance, fees)
    other = model.other+RATE*model.retry
    print("Depth, quota, grants, years, mixed steps, ms/step, % of bill", p.tick/16,
          p.jobs, p.grants, margin.annual(control), total, round(decimal(STEP), 10),
          round(decimal(100*total*STEP/control), 7))

    def revised(ppm):
        saving = STEP*F(ppm, 10**6)
        return [cost-saving*m for cost, m in zip(original, steps, strict=True)]

    # For each i, price_i / price_0 is monotone or constant over the interval.
    # Replace every prefix variance by its upper bound for the full population.
    endpoints = (original, revised(MAX_PPM))
    assert min(endpoints[-1]) > 0
    ratio = max(max(prices)/prices[0] for prices in endpoints)
    population = int(n.sum())
    shortage = variance*population/(4*(stops[-1]-p.jobs))
    packing = order.ball(ratio-1)*order.ball(variance*population).sqrt()/2
    assert 1+order.ball(shortage)+packing < 22
    print("Shortage and uniform packing bounds", round(float(shortage), 6), packing.str(9))

    def bill(ppm, audit=False):
        raw = revised(ppm)
        prices = list(accumulate(raw, max))
        cost = order.Budget(prices, stops, 22).charge(p.jobs)-order.SORT+other
        if audit:
            # Rebuild each price from the independent charge formula, then
            # fund successive increments of the original cumulative floors.
            batches = []
            peak = D(0)
            for (price, key), size, exact in zip(ranked, sizes, raw, strict=True):
                delta = check.audit.price(key, 1, 1)-check.audit.price(key, 1-D(ppm)/10**6, 1)
                reduced = price-decimal(RATE)*delta
                assert abs(reduced-decimal(exact)) < D("1e-40")
                peak = max(peak, reduced)
                batches.append((peak, size))
            funded = check.prefix_price(batches, cap=pricing.CAP)
            independent = check.quote(windows, D(0), decimal(RATE), funded)(p.jobs)
            independent += decimal(screen.setup(p)+p.timed*COMBINED+pricing.EXTRA)
            assert abs(independent-decimal(cost)) < D("1e-25")
        return cost

    assert bill(0, True) == control
    # Counterfactual only: transfer the virtual interval ratios one for one
    # to net device time after paying any added scale and integration costs.
    for extra, sites in enumerate((316_883_992_014, 357_181_881_599)):
        removed = 3*(65_536+32)*1583*(1+extra)
        ppm = removed*10**6//sites
        cost = bill(ppm, True)
        print("Hypothetical transfer, extra wide price, ppm, years saved, %, speedup", extra,
              ppm, margin.annual(control-cost), round(decimal(100*(1-cost/control)), 7),
              round(decimal(control/cost), 9))
    for label, saving in targets:
        target = control-saving
        low, high = 0, MAX_PPM
        while high-low > 1:
            mid = (low+high)//2
            if bill(mid) <= target:
                high = mid
            else:
                low = mid
        before, after = bill(low, True), bill(high, True)
        assert after <= target < before
        raw = revised(high)
        lifted = sum(q < peak for q, peak in zip(raw, accumulate(raw, max), strict=True))
        print(label, "years needed, ppm, us/step, lifted classes, adjacent saved years",
              margin.annual(saving), high, round(decimal(STEP*high/1000), 6), lifted,
              margin.annual(control-before), margin.annual(control-after))


def main(paths):
    live = order.load(paths[0], "<u8", order.REFERENCE[40][2])
    with redirect_stdout(None):
        x, y, keep = pricing.prune.choose(live)
        classes, samples, hazard, variance, fees = order.prepare(paths)
        _, rows, slopes = margin.costs(classes, samples, hazard, variance)
    assert len(x) == len(y) == 2448 and sha256(live[keep]).hexdigest() == pricing.RETAINED
    labels = pricing.labels_for(live, rows)
    streams = [order.load(path, "<u4", digest)
               for path, digest in zip(paths[1:], order.RANKS, strict=True)]
    full = pricing.totals(np.ones(len(live), dtype=bool), live, labels, classes, rows, streams)
    baseline = pricing.plans_for(live, rows, slopes, *full, variance, fees, 0)
    n, hits = pricing.totals(keep, live, labels, classes, rows, streams)
    reduced = pricing.plans_for(live, rows, slopes, n, hits, variance, fees, pricing.EXTRA)
    _, _, floors = pricing.prefix_tables(rows, n, hits)
    shortest, _, _ = screen.height.heights.fourth_heights(live)
    for density in baseline:
        print("Relative yield", density)
        relaxed = screen.optimistic(density, shortest, rows, slopes, fees)
        original = pricing.cheapest(baseline[density], F(1)).bill(1)
        selected = pricing.cheapest(reduced[density], COMBINED)
        control = selected.bill(COMBINED)
        targets = (("Prior gain", original-control), ("One percent", control/100),
                   ("Relaxed", control-min(cost for cost, jobs in relaxed.values())))
        compare(selected, targets, rows, slopes, n, floors[0], variance, fees)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all pricing checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("paths", type=Path, nargs=3, help="40-bit list and paired exposure files")
    with ctx.workprec(224), localcontext(prec=70):
        main(parser.parse_args().paths)
