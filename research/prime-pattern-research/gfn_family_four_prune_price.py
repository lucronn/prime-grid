"""Reprice a frozen fourth-power subgrid using pooled public exposure proposals."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from math import ceil
from pathlib import Path

from flint import arb, ctx
import numpy as np

import gfn_family_four_prune as prune
import gfn_family_four_roots_price as roots

height = roots.height
margin = roots.margin
order = margin.order
independent = height.independent
CAP = 1_620_000
PROPOSALS = 2**21
EXTRA = 86_400_000  # one additional T4-day in milliseconds for planning the trim
RETAINED = "2f7c81632ffd54051fbbb9b012f84cb2c98f7c029e6aa114b035261a17ab0531"
PANELS_US = ((429338, 412911), (431957, 415469), (429377, 412826), (439814, 421805))
M4 = F(sum(pair[1] for pair in PANELS_US), sum(pair[0] for pair in PANELS_US))
SLOW = max(F(trim, full) for full, trim in PANELS_US)


def labels_for(live, rows):
    """Retain original 4096-entry class boundaries even when members are removed."""
    labels = np.full(len(live), -1, dtype=np.int32)
    low = (live & 127).astype(np.int32)
    twos = low & -low
    for a in range(7):
        group = sorted((key, index, count) for index, (_, key, count) in enumerate(rows)
                       if key[2] == 2+4*a)
        labels[twos == 1 << a] = np.repeat([i for _, i, _ in group], [n for _, _, n in group])
    assert labels.min() == 0 and labels.max() == len(rows)-1
    return labels


def totals(keep, live, labels, classes, rows, streams):
    """Count selected rows and all compatible draws, including repeated ranks."""
    keys = [key for _, key, _ in rows]
    n = np.bincount(labels[keep], minlength=len(keys))
    draws = np.concatenate([s[keep[s]] for s in streams])
    hits = np.bincount(labels[draws], minlength=len(keys))
    print("Retained, compatible draws by stream", n.sum(), *(keep[s].sum() for s in streams))
    # Check an independent class assignment using the original sorted value ranks.
    for ranks, counts in ((np.flatnonzero(keep), n), (draws, hits)):
        check = order.assign(classes, live, ranks)
        assert np.array_equal([check[key] for key in keys], counts)
    return n, hits


@cache
def limit(hits):
    value = height.upper(hits)
    assert value == independent.upper(hits)
    return value


def prefix_tables(rows, n, hits):
    """One simultaneous Chernoff bound for each short subset of each price prefix."""
    discounts = np.array([height.heights.H-top-39 for _, (_, top, _), _ in rows])
    levels = np.unique(discounts)
    assert len(rows) == 337 and len(levels) == 60 and levels[0] > 0
    risk = 26*arb(-27).exp()+arb(-25).exp()+23*arb(-32).exp()
    risk += 4*len(levels)*len(rows)*arb(-36).exp()
    assert risk < arb("1e-10")
    eligible = discounts >= levels[:, None]
    size = (eligible*n).cumsum(axis=1)
    count = (eligible*hits).cumsum(axis=1)
    tall = n.cumsum()-size
    lower = np.zeros_like(size)
    coefficient = arb(45*65536*height.POPULATION)/(PROPOSALS*65535)
    for i, j in zip(*np.nonzero(eligible & (size > 0)), strict=True):
        population = int(size[i, j])
        upper = limit(int(count[i, j]))
        bound = population*(-coefficient*upper/population).exp()
        lower[i, j] = int(bound.floor().unique_fmpz())
    floors = np.maximum.accumulate(lower, axis=1)
    assert np.all(tall[0] == 0)
    print("Total union debit, hit upper, 85-bit mean floor", risk.str(9),
          limit(int(hits.sum())), floors[0, -1])
    return discounts, tall, floors


def direct_tables(discounts, n, hits):
    """Recount in scalar order, evaluating each bound using Decimal arithmetic."""
    levels = sorted(set(map(int, discounts)))
    other = np.empty((len(levels), len(n)), dtype=np.int64)
    floors = np.empty_like(other)
    for i, level in enumerate(levels):
        population = compatible = excluded = best = 0
        for j, discount in enumerate(discounts):
            if discount >= level:
                population += int(n[j])
                compatible += int(hits[j])
                value = independent.short_floor(population, compatible, proposals=PROPOSALS)
                best = max(best, value)
            else:
                excluded += int(n[j])
            other[i, j] = excluded
            floors[i, j] = best
    return other, floors


def credits(discounts, tall, floors):
    """Check the fast height envelope against all price prefixes at once."""
    increments = np.diff(np.unique(discounts), prepend=0)
    panels = {tick: height.envelope(discounts, tall, floors[0], floors, tick)
              for tick in range(height.FIRST, height.LAST+1)}

    @cache
    def reference(k, tick):
        # Use explicit minima and maxima, without the ordered-envelope trick.
        scaled = floors if tick == 1360 else floors*(9997*1360)//(10_000*tick)
        whole = np.minimum(k, scaled[0])-tall
        short = np.minimum(k-tall, scaled)
        protected = np.maximum(whole, short).max(axis=1)
        return int(increments @ np.maximum(0, protected-height.DEVIATION))

    return panels, reference


def packing(rows, slopes, n, floors, variance):
    """Fund the cheapest survivors, allowing for stochastic undersupply and packing."""
    prices = [p+(height.RATE-height.primary.RATIO)*slopes[key] for p, key, _ in rows]
    counts = {key: int(size) for (_, key, _), size in zip(rows, n, strict=True)}
    ranked = height.check.ranked_classes(counts, roots.decimal(height.RATE))
    assert [key for _, key in ranked] == [key for _, key, _ in rows]
    assert all(abs(roots.decimal(p)-d) < D("1e-40")
               for p, (d, _) in zip(prices, ranked, strict=True))
    population = int(n.sum())
    mean = int(floors[-1])
    assert mean > CAP
    shortage = variance*population/(4*(mean-CAP))
    count = 0
    packing_loss = arb(0)
    for i in range(1, len(prices)):
        count += int(n[i-1])
        delta = prices[i]-prices[i-1]
        assert delta > 0
        packing_loss += order.ball(delta/(2*prices[0]))*order.ball(variance*count).sqrt()
    loss = int((order.ball(shortage)+1+packing_loss).ceil().unique_fmpz())
    assert order.ball(variance*population).sqrt()/2+loss < height.DEVIATION
    print("Shortage, packing, rounded total loss", float(shortage), float(packing_loss), loss)
    batches = [(price, int(size)) for (price, _), size in
               zip(ranked, np.diff(floors, prepend=0), strict=True)]
    funded = height.check.prefix_price(batches, cap=CAP)
    return order.Budget(prices, floors.tolist(), loss), funded


@dataclass(frozen=True)
class Price:
    tick: int
    jobs: int
    grants: int
    prior: D
    score: D
    fixed: F
    timed: F

    def bill(self, ratio):
        return self.fixed+self.timed*ratio


def plans_for(live, rows, slopes, n, hits, variance, fees, extra):
    discounts, tall, floors = prefix_tables(rows, n, hits)
    other, checked = direct_tables(discounts, n, hits)
    assert np.array_equal(tall, other) and np.array_equal(floors, checked)
    budget, funded = packing(rows, slopes, n, floors[0], variance)
    panels, reference = credits(discounts, tall, floors)
    low, _, tallest = height.heights.fourth_heights(live)
    inventory = height.heights.Inventory(D(85), height.heights.SCREEN.DEBIT,
                                          low, tallest, D(budget.loss), panels[height.LAST])
    result = {}
    for density in (D(1), D(".99")):
        with redirect_stdout(None):
            raw = order.plans(density, budget.loss, fees)
            adjusted = height.adjusted(raw, inventory, density, panels, reference, "terminal", fees)
            plans = margin.choices(adjusted, budget, rows, slopes, fees)
        prices = []
        for plan, (tick, trial, prior, _, _) in zip(plans, adjusted, strict=True):
            assert plan.tick == tick and plan.jobs <= CAP
            assert prior < height.TARGET <= trial.score
            fixed = roots.price(plan, F(0), funded)+extra
            timed = roots.timed(plan)
            assert fixed+timed == roots.price(plan, F(1), funded)+extra
            prices.append(Price(tick, plan.jobs, plan.grants, prior, trial.score, fixed, timed))
        assert len(prices) == 49
        assert all(a.jobs > b.jobs and a.timed < b.timed for a, b in zip(prices, prices[1:]))
        result[density] = prices
        print("Yield, minimum and maximum funded quota", density, prices[-1].jobs, prices[0].jobs)
    return result


def cheapest(menu, ratio):
    return min(menu, key=lambda plan: plan.bill(ratio))


def report(density, full, trimmed):
    original = cheapest(full, F(1))
    cost = original.bill(1)

    def show(name, rate, plan):
        bill = plan.bill(rate)
        print(name, "ratio, bits, jobs, grants, years, saved years, avoided tests, % saving, speedup",
              round(float(rate), 9), plan.tick/16, plan.jobs, plan.grants, margin.annual(bill),
              margin.annual(cost-bill), original.jobs-plan.jobs, round(float(100*(1-bill/cost)), 7),
              round(float(cost/bill), 9))
        print("Delivery bracket", round(plan.prior, 16), round(plan.score, 16))

    print("Matched yield", density)
    show("Full", F(1), original)
    for name, ratio in (("Equal", F(1)), ("By keys", F(2448, 2675)),
                        ("Pooled CPU", M4), ("Worst CPU panel", SLOW)):
        show(name, ratio, cheapest(trimmed, ratio))
    at_cut = next(plan for plan in trimmed if plan.tick == original.tick)
    print("Trim fixed-cut extra jobs and non-timed years", at_cut.jobs-original.jobs,
          margin.annual(at_cut.fixed-original.fixed))
    price_tie = max((cost-p.fixed)/p.timed for p in trimmed)
    # A plan with fewer jobs must undercut every plan with at least the old quota.
    more = [p for p in trimmed if p.jobs >= original.jobs]
    fewer = [p for p in trimmed if p.jobs < original.jobs]
    job_tie = max(min((q.fixed-p.fixed)/(p.timed-q.timed) for q in more) for p in fewer)
    epsilon = F(1, 10**12)
    for sign in (-1, 1):
        ratio = price_tie+sign*epsilon
        assert sign*(cheapest(trimmed, ratio).bill(ratio)-cost) > 0
        best = cheapest(trimmed, job_tie+sign*epsilon)
        assert (best.jobs < original.jobs) == (sign < 0)
    print("Cost and test-count crossover, % timed reduction",
          round(float(100*(1-price_tie)), 9), round(float(100*(1-job_tie)), 9))


def combined(full, trimmed):
    """Transfer the three observed arm rates on a common ungrouped reference."""
    runs = (
        ("CPU pooled", 2385003, 1820184, 1744926),
        ("CPU worst incremental panel", 584527, 442240, 429162),
        ("CPU worst incremental width", 288961, 218115, 214750),
        ("Elapsed pooled", 2396686961, 1844442454, 1755394589),
        ("Elapsed worst incremental panel", 585294166, 442279539, 429847088),
        ("Elapsed worst incremental width", 290943001, 219114376, 216751544),
    )
    original = cheapest(full, F(1))
    cost = original.bill(1)
    for name, simple, grouped, compact in runs:
        old_rate, new_rate = F(grouped, simple), F(compact, simple)
        old = cheapest(full, old_rate)
        new = cheapest(trimmed, new_rate)
        old_cost = old.bill(old_rate)
        new_cost = new.bill(new_rate)
        tie = max((old_cost-p.fixed)/p.timed for p in trimmed)
        assert (new_cost < old_cost) == (new_rate < tie)
        print(name, "grouped bits, jobs and years, combined bits, jobs, grants and years",
              old.tick/16, old.jobs, margin.annual(old_cost), new.tick/16, new.jobs, new.grants,
              margin.annual(new_cost))
        print("Overall tests avoided, years, %, speedup, incremental tests, years, % tie",
              original.jobs-new.jobs, margin.annual(cost-new_cost),
              round(float(100*(1-new_cost/cost)), 7), round(float(cost/new_cost), 9),
              old.jobs-new.jobs, margin.annual(old_cost-new_cost), round(float(100*(1-tie/old_rate)), 6))
        if name == "CPU pooled":
            print("Combined delivery bracket", round(new.prior, 16), round(new.score, 16))


def main(paths):
    for density, plans, _, funded in roots.plans_for(paths):
        total, jobs = min((roots.price(p, F(1), funded), p.jobs) for p in plans)
        expected = (1_548_532, D("92111.947095")) if density == 1 else (1_564_182, D("93026.201518"))
        assert (jobs, round(margin.annual(total), 6)) == expected
        print("Original unpooled control", density, jobs, margin.annual(total))
    live = order.load(paths[0], "<u8", order.REFERENCE[40][2])
    with redirect_stdout(None):
        x, y, keep = prune.choose(live)
        classes, samples, hazard, variance, fees = order.prepare(paths)
        _, rows, slopes = margin.costs(classes, samples, hazard, variance)
    assert len(x) == len(y) == 2448 and sha256(live[keep]).hexdigest() == RETAINED
    labels = labels_for(live, rows)
    streams = [order.load(path, "<u4", digest)
               for path, digest in zip(paths[1:], order.RANKS, strict=True)]
    assert [len(ranks) for ranks in streams] == [17584, 17518]
    print("Full grid")
    full = totals(np.ones(len(live), dtype=bool), live, labels, classes, rows, streams)
    baseline = plans_for(live, rows, slopes, *full, variance, fees, 0)
    print("Trimmed grid")
    trimmed = totals(keep, live, labels, classes, rows, streams)
    reduced = plans_for(live, rows, slopes, *trimmed, variance, fees, EXTRA)
    for density, controls in baseline.items():
        report(density, controls, reduced[density])
        combined(controls, reduced[density])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable inventory and tariff checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("paths", type=Path, nargs=3, help="Public 40-bit list and both rank files")
    with ctx.workprec(224), localcontext(prec=70):
        main(parser.parse_args().paths)
