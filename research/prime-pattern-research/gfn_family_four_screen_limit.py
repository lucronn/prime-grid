"""Measure the headroom of free late screening under the pooled fourth-power tariff."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from hashlib import sha256
from math import ceil
from pathlib import Path

from flint import arb, ctx
import numpy as np

import gfn_family_four_prune_price as pricing

height, order, margin = pricing.height, pricing.order, pricing.margin
depth, decimal = pricing.roots.depth, pricing.roots.decimal
check, primary = height.check, height.primary
RATE = height.RATE
GROUPED = F(1_820_184, 2_385_003)
COMBINED = F(1_744_926, 2_385_003)


def setup(p):
    windows = depth.windows_at(p.tick)
    later = windows-depth.EARLY
    charge = ((later+63)//64)*depth.SETUP_MS
    assert charge+p.timed == depth.screen(windows)
    return charge


def retry(grants):
    return primary.square.PREMIUM*grants*primary.SPAN*primary.square.menu.MIXED


def optimistic(density, shortest, rows, slopes, fees):
    """Free late work, shortest scores and free access to cheapest shallow classes."""
    counts = {key: size for _, key, size in rows}
    ranked = check.ranked_classes(counts, decimal(RATE))
    funded = check.prefix_price([(price, counts[key]) for price, key in ranked])
    values = [price+(RATE-primary.RATIO)*slopes[key] for price, key, _ in rows]
    assert min(values) > 0 and [key for _, key in ranked] == [key for _, key, _ in rows]
    budget = order.Budget(values, np.cumsum(list(counts.values())).tolist(), 0)
    mean = D(".00622298")*D("1.00000002")
    event = 1-(-mean).exp()
    first = 318*mean**3/6*(1-event**8)/(1-event)
    assert abs(first-height.first_loss()) < D("1e-50")
    results = {}
    for tick in range(height.FIRST, height.LAST+1):
        w = depth.windows_at(tick)
        factor, ppm = height.sign_multiplier(w, True)
        jobs = height.optimistic(w, factor*density, shortest)
        # Independently reconstruct the optimistic delivery on both integers.
        p = D("1.7810724179901979")*(1-D(ppm)/10**6)*density/shortest
        p *= 46+D(w).ln()/D(2).ln()
        needed = height.TARGET+height.heights.SCREEN.DEBIT
        assert (1-first)*(1-(1-p)**(jobs-1)) < needed <= (1-first)*(1-(1-p)**jobs)
        assert 1_500_000 < jobs <= pricing.CAP
        grants = check.retry_count(jobs)
        assert grants == primary.grants(jobs)
        fixed, _ = primary.base_fees(jobs, w, fees)
        cost = fixed+budget.charge(jobs)-order.SORT+(RATE-1)*retry(grants)
        alternate = check.quote(w, D(0), decimal(RATE), funded)(jobs)-order.SORT
        assert abs(decimal(cost)-alternate) < D("1e-25")
        results[tick] = (cost, jobs)
    return results


def arithmetic_plan(p, rows, slopes, n, floors, variance, fees):
    """Reprice the same ordered primary assignments and retry grants at fixed depth."""
    sizes = np.diff(floors, prepend=0)
    counts = {key: int(size) for (_, key, _), size in zip(rows, n, strict=True)}
    slope = correction = F(0)
    remaining = p.jobs
    for (price, key, _), size in zip(rows, sizes, strict=True):
        take = min(remaining, int(size))
        slope += take*slopes[key]
        correction += take*(price-primary.RATIO*slopes[key])
        remaining -= take
    assert remaining == 0
    windows = depth.windows_at(p.tick)
    fixed, _ = primary.base_fees(p.jobs, windows, fees)
    restarts = retry(p.grants)
    other = fixed+order.SORT+pricing.EXTRA-restarts+setup(p)+p.timed*COMBINED
    plan = margin.Plan(p.tick, p.jobs, p.grants, windows, slope, correction, restarts, other, F(0))
    assert plan.bill(RATE, 0) == p.bill(COMBINED)

    def verify(rate):
        ranked = check.ranked_classes(counts, decimal(rate))
        assert [key for _, key in ranked] == list(counts)
        batches = [(price, int(size)) for (price, _), size in zip(ranked, sizes, strict=True)]
        funded = check.prefix_price(batches, cap=pricing.CAP)
        quote = check.quote(windows, D(0), decimal(rate), funded)(p.jobs)
        quote += decimal(setup(p)+p.timed*COMBINED+pricing.EXTRA)
        assert abs(quote-decimal(plan.bill(rate, 0))) < D("1e-25")
        # The existing 22-job loss allowance must cover packing at this rate.
        prices = [price+(rate-primary.RATIO)*slopes[key] for price, key, _ in rows]
        assert min(prices) > 0
        packing = arb(0)
        for a, b, population in zip(prices[:-1], prices[1:], n.cumsum()[:-1], strict=True):
            assert b > a
            packing += order.ball((b-a)/(2*prices[0]))*order.ball(variance*int(population)).sqrt()
        shortage = variance*int(n.sum())/(4*(int(floors[-1])-pricing.CAP))
        assert 1+order.ball(shortage)+packing < 22

    verify(RATE)
    return plan, verify


def compare(density, full, trim, relaxed, model, verify):
    base = pricing.cheapest(trim, COMBINED)
    control = base.bill(COMBINED)
    original = pricing.cheapest(full, F(1)).bill(1)
    assert control < pricing.cheapest(full, GROUPED).bill(GROUPED)
    if density == 1:
        assert base.jobs == 1_540_626 and round(margin.annual(control), 6) == D("91668.142876")
    print("Yield, combined depth, jobs, years, previous saving", density, base.tick/16, base.jobs,
          margin.annual(control), margin.annual(original-control))
    for label, menu in (("full", full), ("trim", trim)):
        assert len(menu) == len(relaxed) == 49
        for p in menu:
            lower, jobs = relaxed[p.tick]
            assert lower < p.fixed-setup(p) < p.fixed and jobs <= p.jobs
        for name, keep in (("free timed", True), ("free late", False)):
            cost, tick, jobs = min((p.fixed if keep else p.fixed-setup(p), p.tick, p.jobs)
                                   for p in menu)
            print(label, name, "depth, jobs, years, saved years, avoided jobs, %", tick/16,
                  jobs, margin.annual(cost), margin.annual(control-cost), base.jobs-jobs,
                  round(float(100*(1-cost/control)), 7))
    lower, tick, jobs = min((c, tick, n) for tick, (c, n) in relaxed.items())
    print("Relaxed depth, jobs, years, saved years, avoided jobs, %, speedup", tick/16, jobs,
          margin.annual(lower), margin.annual(control-lower), base.jobs-jobs,
          round(float(100*(1-lower/control)), 7), round(float(control/lower), 9))
    print("Arithmetic years, raw retry years, % of bill", margin.annual(RATE*model.steps),
          margin.annual(RATE*model.retry), round(float(100*RATE*(model.steps+model.retry)/control), 7))
    for reduction in (F(1, 100), F(227, 10_000)):
        rate = RATE*(1-reduction)
        verify(rate)
        cost = model.bill(rate, 0)
        print("Arithmetic drop %, years, saved years, % saved",
              float(100*reduction), margin.annual(cost), margin.annual(control-cost),
              round(float(100*(1-cost/control)), 7))
    assert cost < lower
    targets = [("prior gain", 2*control-original),
               ("free timed", min(p.fixed for p in full+trim)),
               ("free late", min(p.fixed-setup(p) for p in full+trim)), ("relaxed", lower)]
    for label, target in targets:
        rate = model.crossing(target, 0)
        step = F(1, 10**12)
        assert model.bill(rate, 0) <= target < model.bill(rate+step, 0)
        for r in (rate-step, rate+step):
            verify(r)
        ppm = ceil((1-rate/RATE)*10**6)
        sufficient = RATE*(1-F(ppm, 10**6))
        verify(sufficient)
        assert model.bill(sufficient, 0) <= target < model.bill(sufficient+RATE/10**6, 0)
        print(label, "arithmetic reduction %, absolute factor, sufficient integer ppm",
              round(float(100*(1-rate/RATE)), 9), round(float(rate), 12), ppm)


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
    shortest, _, _ = height.heights.fourth_heights(live)
    for density in baseline:
        relaxed = optimistic(density, shortest, rows, slopes, fees)
        selected = pricing.cheapest(reduced[density], COMBINED)
        model, verify = arithmetic_plan(selected, rows, slopes, n, floors[0], variance, fees)
        compare(density, baseline[density], reduced[density], relaxed, model, verify)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all pricing checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("paths", type=Path, nargs=3, help="40-bit list and paired exposure files")
    with ctx.workprec(224), localcontext(prec=70):
        main(parser.parse_args().paths)
