"""Reoptimize public fourth-power screen depths under hypothetical timing changes."""
from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from pathlib import Path

from flint import ctx
import numpy as np

import gfn_family_four_depth as depth
import gfn_family_join_height as height

margin = height.margin
decimal = margin.decimal
PANELS_US = ((579841, 440549), (583861, 446867), (576103, 439569), (603346, 455666))
POOLED = F(sum(new for _, new in PANELS_US), sum(old for old, _ in PANELS_US))
SLOWEST = max(F(new, old) for old, new in PANELS_US)
RATIOS = (("base", F(1)), ("half", (1+POOLED)/2), ("slowest", SLOWEST),
          ("pooled", POOLED), ("free timed", F(0)))


def plans_for(paths):
    """Use the terminal case, with both score calculations at each adjacent quota."""
    reference = height.independent.build(paths)
    with redirect_stdout(None):
        classes, samples, hazard, variance, fees = margin.order.prepare(paths)
        budget, rows, slopes = margin.costs(classes, samples, hazard, variance)
        funded = margin.independent(paths)(height.RATE)
    live = np.memmap(paths[0], mode="r", dtype="<u8")
    low, _, tallest = height.heights.fourth_heights(live)
    discounts, _, tall, short = height.subset_tables(rows, samples, variance)
    whole = np.asarray(budget.floors)
    credits = {tick: height.envelope(discounts, tall, whole, short, tick)
               for tick in range(height.FIRST, height.LAST+1)}
    initial = height.heights.Inventory(D(85), height.heights.SCREEN.DEBIT, low, tallest,
                                       D(budget.loss), credits[height.LAST])
    for density in (D(1), D(".99")):
        with redirect_stdout(None):
            raw = margin.order.plans(density, budget.loss, fees)
            updated = height.adjusted(raw, initial, density, credits, reference, "terminal", fees)
            plans = margin.choices(updated, budget, rows, slopes, fees)
        scores = {tick: (prior, p.score) for tick, p, prior, *_ in updated}
        yield density, plans, scores, funded


def timed(plan):
    later = plan.windows-depth.EARLY
    assert depth.screen(plan.windows) == plan.late*depth.WIDTH
    return later*depth.RAW_MS*depth.RESERVE


def price(plan, ratio, funded):
    cost = plan.bill(height.RATE, depth.WIDTH)-(1-ratio)*timed(plan)
    # The independent quote applies the ratio to the whole screen. Restore
    # the original setup charge for every batch, including a partial last one.
    scaled = D("1.1880153")*decimal(ratio)
    quote = height.check.quote(plan.windows, scaled, decimal(height.RATE), funded)
    batches = (plan.windows-2**26+63)//64
    setup = (D("1.1880153")-scaled)*D("353.919623")*batches
    assert plan.grants == height.check.retry_count(plan.jobs)
    assert abs(quote(plan.jobs)+setup-decimal(cost)) < D("1e-25")
    return cost


def report(density, plans, scores, funded):
    assert len(plans) == 49
    results = {label: min(((price(p, ratio, funded), p) for p in plans), key=lambda r: r[0])
               for label, ratio in RATIOS}
    base, old = results["base"]
    expected = (1_548_532, D("92111.947095")) if density == 1 else (1_564_182, D("93026.201518"))
    assert old.tick == 1350 and (old.jobs, round(margin.annual(base), 6)) == expected
    print("Relative yield, timed years, setup years", density, margin.annual(timed(old)),
          margin.annual(old.late*depth.WIDTH-timed(old)))
    for label, ratio in RATIOS:
        cost, best = results[label]
        prior, score = scores[best.tick]
        assert prior < height.TARGET <= score
        print(label, "ratio, depth, jobs, grants, years, saved %, speedup",
              round(decimal(ratio), 9), best.tick/16, best.jobs, best.grants, margin.annual(cost),
              round(decimal(100*(base-cost)/base), 7), round(decimal(base/cost), 8))
        print("Jobs avoided, fixed savings, extra savings, bracket", old.jobs-best.jobs,
              margin.annual((1-ratio)*timed(old)), margin.annual(price(old, ratio, funded)-cost),
              round(prior, 16), round(score, 16))

    # The difference to a deeper plan decreases linearly with the time saved.
    reduction, tick = min(((p.bill(height.RATE, depth.WIDTH)-base)/(timed(p)-timed(old)), p.tick)
                          for p in plans if p.tick > old.tick)
    assert 0 < reduction < 1
    for sign in (-1, 1):
        ratio = 1-reduction+sign*F(1, 10**12)
        winner = min(plans, key=lambda p: price(p, ratio, funded))
        assert winner.tick == (old.tick if sign > 0 else tick)
    print("First tie, timing drop % and depth", round(decimal(100*reduction), 9), tick/16)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("paths", type=Path, nargs=3, help="40-bit live z and both rank files")
    with ctx.workprec(224), localcontext() as context:
        context.prec = 70
        for scenario in plans_for(parser.parse_args().paths):
            report(*scenario)
