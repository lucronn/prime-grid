"""Count affordable shorter candidates by price prefix and screening depth."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from dataclasses import replace
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from functools import cache
from math import ceil
from pathlib import Path

from flint import arb, ctx
import numpy as np

import gfn_family_four_height_floor as heights
import gfn_family_join_height_check as independent
from gfn_family_four_depth import windows_at
from gfn_family_join_price import BASE, SPACING, margin
from gfn_family_square_sign import interval_bound


RATE = F(SPACING["plus_both"], BASE[1])
FIRST, LAST = 82*16, 85*16
DEVIATION = 956
POPULATION = 4_093_353
YEAR = heights.YEAR
TARGET = heights.TARGET
primary = margin.primary
check = margin.check


@cache
def upper(hits):
    """Invert the lower tail at exponent 36 using interval arithmetic."""
    if hits == 0:
        return 36

    def penalty(n):
        return n-hits-hits*(arb(n)/hits).log()

    lo, hi = hits, 2*hits+144
    while hi-lo > 1:
        mid = (lo+hi)//2
        if penalty(mid) < 36:
            lo = mid
        else:
            hi = mid
    assert penalty(lo) < 36 < penalty(hi)
    return hi


def subset_tables(rows, samples, variance):
    """Estimate exposure separately on every shorter part of a price prefix."""
    n = np.array([count for _, _, count in rows], dtype=np.int64)
    discounts = np.array([heights.H-top-39 for _, (_, top, _), _ in rows])
    levels = np.unique(discounts)
    assert levels[0] > 0 and len(levels) == 60 and n.sum() == POPULATION
    assert variance < F("0.874093") and margin.order.ball(variance*POPULATION).sqrt()/2+10 < DEVIATION
    # Cover the incumbent ranks, five prior orderings, and two sets of subset draws.
    risk = 26*arb(-27).exp()+arb(-25).exp()+23*arb(-32).exp()
    risk += len(samples)*len(rows)*len(levels)*arb(-36).exp()
    assert risk < arb("1e-10")
    print("Levels, price classes, union debit", len(levels), len(rows), risk.str(10))
    short = discounts >= levels[:, None]
    sizes = (short*n).cumsum(axis=1)
    tall = n.cumsum()-sizes
    hits = []
    for sample in samples:
        counts = np.array([sample[key] for _, key, _ in rows])
        assert counts.sum() == sample.total()
        hits.append((short*counts).cumsum(axis=1))
    observed = np.minimum(*hits)
    coefficient = arb(45*65_536*POPULATION)/((1 << 20)*65_535)
    estimates = np.zeros_like(sizes)
    for i, j in zip(*np.nonzero(short), strict=True):
        size = int(sizes[i, j])
        count = upper(int(observed[i, j]))
        lower = size*(-coefficient*count/size).exp()
        estimates[i, j] = int(lower.floor().unique_fmpz())
    # Between successive short classes the subset is constant. Earlier floors
    # are also valid for the enlarged set by containment.
    return discounts, n, tall, np.maximum.accumulate(estimates, axis=1)


def transfer(tick):
    """Optional field-GRH lower multiplier on survival at a shallower depth."""
    if tick == LAST:
        return F(1)
    assert FIRST <= tick < LAST
    x = windows_at(tick) << 46
    degree = 4*heights.N
    log_depth = arb(x).log()/arb(2).log()
    error = interval_bound(x, degree)+interval_bound(1 << 85, degree)
    ratio = F(9997*LAST, 10000*tick)
    assert error < arb("0.0003")
    assert 1 < margin.order.ball(ratio) < 85*(-error).exp()/log_depth
    # Independent rational check with log2(x) <= (tick+10^-6)/16.
    assert x**16*10**8 < (1 << tick)*(10**8+1)
    upper = independent.sign_error(x, degree)+independent.sign_error(1 << 85, degree)
    assert ratio*(tick+F(1, 10**6)) < LAST*(1-upper)
    return ratio


def envelope(discounts, tall, whole, short, tick):
    """A prefix contributes min(cap, k-tall). Only two adjacent terms can win."""
    scale = transfer(tick)

    def lift(counts):
        return counts*scale.numerator//scale.denominator

    caps = np.maximum(lift(whole)-tall, lift(short))
    caps = np.maximum.accumulate(caps, axis=1)
    assert np.all(caps+tall <= POPULATION)
    increments = np.diff(np.unique(discounts), prepend=0)
    # Empty and exhausted sentinels keep both neighbors defined. Offsetting
    # each row lets one searchsorted call handle all thresholds.
    cuts = np.pad(tall, ((0, 0), (1, 1)), constant_values=(0, POPULATION))
    caps = np.pad(caps, ((0, 0), (1, 1)))
    offsets = np.arange(len(increments))*(POPULATION+1)
    switch = (cuts+caps+offsets[:, None]).ravel()
    assert np.all(switch[1:] >= switch[:-1])
    caps = caps.ravel()
    cuts = cuts.ravel()

    @cache
    def credit(k):
        assert 0 <= k <= check.audit.CAP
        right = np.searchsorted(switch, offsets+k, side="right")
        lower = np.maximum(caps[right-1], k-cuts[right])
        return int(increments @ np.maximum(lower-DEVIATION, 0))

    return credit


def first_loss():
    mean = primary.RECOVERY.pool.ONE*heights.SCREEN.INFLATION
    assert primary.RECOVERY.INTERVALS == 318 and primary.RECOVERY.ATTEMPTS == 8
    return 318*mean**3/6*sum((1-(-mean).exp())**i for i in range(8))


def exclude_earlier(data, density, jobs):
    """Rule out smaller quotas even when a change in grant count changes risk."""
    p = heights.SCREEN.PROBABILITY*density*data.bits
    assert 0 < p < D("5e-7") and data.shortest >= 332_192_807
    # Even giving every job the shortest possible height leaves the first
    # fifteen incumbent blocks insufficient. Above them the debit is fixed.
    assert 1-(1-p*heights.H/data.shortest)**1_500_000 < TARGET
    assert data.shortage < 15_000 and jobs <= check.audit.CAP
    for q in range(jobs-1, jobs-17, -1):
        gross = data.prefix_floor(p, q, 1-data.shortage/q, "prefix")
        if (1-first_loss())*gross-data.debit < TARGET:
            return
        assert data.scores(q, density, "prefix") < TARGET
    raise AssertionError("Extend the direct comparison of earlier quotas")


def crossing(data, density, start):
    """Locate a funded quota, checking delivery on both sides of the integer."""
    p = heights.SCREEN.PROBABILITY*density*data.bits
    n = start
    score = data.scores(n, density, "prefix")
    for _ in range(8):
        # Estimate the step from a uniform list. Every decision below uses
        # the full price-prefix and incident calculation at the new integer.
        step = ceil((TARGET-score)/(p*(1-p)**n))
        if step == 0:
            before = data.scores(n-1, density, "prefix")
            if before < TARGET <= score:
                exclude_earlier(data, density, n)
                return n, before, score
            step = -1
        n += step
        assert 1_500_000 < n <= check.audit.CAP
        score = data.scores(n, density, "prefix")
    raise AssertionError("No adjacent crossing")


@cache
def sign_multiplier(windows, fourth):
    """Apply the adverse log error at this family's physical cutoff."""
    degree = heights.N*(4 if fourth else 1)
    x = windows << (46 if fourth else 44)
    error = interval_bound(x, degree)
    ppm = int((error*10**6).ceil().unique_fmpz())
    assert independent.sign_error(x, degree)*10**6 < ppm
    # The old prime-rate constant rounds slightly upward.
    base = D("1.7810724179901979")
    assert arb.const_euler().exp() > arb(str(base))
    density = base*(1-D(ppm)/10**6)/(heights.SCREEN.PROBABILITY*heights.H)
    assert 0 < ppm < 250 and 0 < density < 1
    return density, ppm


def incumbent_cost(data, bill, with_sign):
    """Reprice all 14 released incumbent depths with the fixed block ranks."""
    grid = heights.MENU.grid
    cases = []
    for windows in grid.windows():
        bits = grid.BITS(windows)
        trial = replace(data, bits=bits, debit=heights.SCREEN.DEBIT+D(3)/((windows << 22)-1))
        guess = min(grid.OLD[0], ceil(1_578_725*data.bits/bits))
        density, ppm = sign_multiplier(windows, False) if with_sign else (D(1), 0)
        jobs, before, score = crossing(trial, density, guess)
        assert jobs <= grid.OLD[0]
        cost = bill(jobs, windows)
        cases.append((cost, bits, jobs, before, score, ppm))
        if not with_sign and windows == heights.incumbent.WINDOWS:
            assert jobs == 1_578_725 and round(cost/YEAR, 6) == D("93282.741276")
    assert len(cases) == 14
    first, second = sorted(cases)[:2]
    cost, bits, jobs, before, score, ppm = first
    print("B sign ppm, bits, jobs, grants, preceding and current, years, gap in years", ppm,
          round(bits, 6), jobs, primary.grants(jobs), round(before, 16), round(score, 16),
          round(cost/YEAR, 9), round((second[0]-cost)/YEAR, 8))
    return F(cost)


def control_prices():
    data, bill = heights.b_inventory()
    strict = heights.incumbent.PLANS[D(1)].jobs+1
    assert data.scores(strict-1, D(1), "uniform") < TARGET <= data.scores(strict, D(1), "uniform")
    price = F(bill(strict))
    assert margin.annual(price).quantize(D(".000001")) == D("93490.763123")
    return price, incumbent_cost(data, bill, False), incumbent_cost(data, bill, True)


def verify_delivery(data, density, n, expected, tick, reference):
    """Reconstruct the score by summing first-hit mass over the recovery blocks."""
    grants, risks = check.audit.risks(n)
    assert primary.grants(n) == grants
    p = D("1.781072417990198")*data.bits*density/heights.H
    fill = 1-data.shortage/n
    mass = D(0)
    total = D(0)
    gaps = check.audit.recovery.MASS.gaps
    for gap, risk in reversed(list(zip(gaps, risks, strict=True))):
        k = n-gap
        credit = reference(k, tick)
        assert credit == data.credits(k)
        miss = (1-p)**k
        maximum = k*(heights.H-data.shortest)
        span = p*maximum/(heights.H*(1-p))
        chord = fill*(1-miss)+miss*(1-(-span).exp())*credit/maximum
        padded = 1-(1-p*heights.H*k/data.tallest_sum(k))**k-data.shortage*p*heights.H/data.shortest
        current = max(chord, padded)
        assert current >= mass
        total += (current-mass)*(1-risk)
        mass = current
    assert abs(total-data.debit-expected) < D("1e-40")


def optimistic(windows, density, shortest):
    """Necessary job count under this certificate even with perfect short stock."""
    p = heights.SCREEN.PROBABILITY*heights.H*density*heights.MENU.grid.BITS(4*windows)/shortest
    required = (TARGET+heights.SCREEN.DEBIT)/(1-first_loss())
    jobs = ceil((1-required).ln()/(1-p).ln())
    assert 1-(1-p)**(jobs-1) < required <= 1-(1-p)**jobs
    return jobs


def adjusted(raw, data, density, credits, reference, mode, fees):
    result = []
    for tick, base, *_ in raw:
        windows = base.windows
        assert windows == windows_at(tick)
        level = tick if mode in ("field", "terminal") else LAST
        effective = density*sign_multiplier(windows, True)[0] if mode == "terminal" else density
        credit = credits[level]
        trial = replace(data, credits=credit, bits=heights.MENU.grid.BITS(4*windows),
                        debit=heights.SCREEN.DEBIT+D(256)/((windows << 22)-1))
        jobs, previous, score = crossing(trial, effective, base.jobs)
        assert optimistic(windows, effective, trial.shortest) <= jobs <= base.jobs
        if mode != "layers":
            verify_delivery(trial, effective, jobs-1, previous, level, reference)
            verify_delivery(trial, effective, jobs, score, level, reference)
        plan = replace(base, jobs=jobs, grants=primary.grants(jobs), score=score)
        fixed, late = primary.base_fees(jobs, windows, fees)
        result.append((tick, plan, previous, fixed, late))
    return result


def break_even(plans, funding, control, screen):
    for fraction in (F(1), F(99, 100)):
        target = control*fraction
        boundary, tick = max((p.crossing(target, screen), p.tick) for p in plans)
        for side in (-1, 1):
            ratio = boundary + F(side, 10**15)
            assert margin.LOW <= ratio <= margin.HIGH
            prices = funding(ratio)
            price = min(check.quote(p.windows, margin.decimal(screen),
                                    margin.decimal(ratio), prices)(p.jobs) for p in plans)
            assert side*(price-margin.decimal(target)) > 0
        print("Cutoff, bits, premium %", fraction, tick/16, margin.percent(boundary))


def report(label, plans, raw, density, funding, control, shortest):
    funded = funding(RATE)
    scores = {tick: (prior, p.score) for tick, p, prior, _, _ in raw}
    for name, screen in margin.SCREENS.items():
        bills = []
        relaxed = []
        for plan in plans:
            cost = plan.bill(RATE, screen)
            quote = check.quote(plan.windows, margin.decimal(screen), margin.decimal(RATE), funded)
            assert abs(margin.decimal(cost)-quote(plan.jobs)) < D("1e-25")
            bills.append((cost, plan))
            if label == "subset":
                fewest = optimistic(plan.windows, density, shortest)
                relaxed.append((quote(fewest)/YEAR, plan.tick, fewest))
        (cost, best), (runner, _) = sorted(bills, key=lambda row: row[0])[:2]
        print(label, density, name, best.tick/16, best.jobs, best.grants, margin.annual(cost),
              round(margin.decimal(100*(1-cost/control)), 7),
              round(margin.decimal(control/cost), 8), margin.annual(runner-cost))
        if name == "width" and label in ("subset", "field", "terminal"):
            print("Adjacency", *(round(x, 16) for x in scores[best.tick]))
        if label == "terminal":
            print("Adverse terminal log ppm", sign_multiplier(best.windows, True)[1])
        if label == "subset":
            minimum, tick, jobs = min(relaxed)
            print("Optimistic years, depth, jobs, remaining room",
                  round(minimum, 9), tick/16, jobs, round(margin.decimal(cost/YEAR)-minimum, 6))
            break_even(plans, funding, control, screen)


def run(paths):
    independent.controls()
    uniform, control, terminal = control_prices()
    reference = independent.build(paths)
    with redirect_stdout(None):
        classes, samples, hazard, variance, fees = margin.order.prepare(paths)
        budget, rows, slopes = margin.costs(classes, samples, hazard, variance)
        funding = margin.independent(paths)
    assert budget.loss == 10 and budget.floors[-1] == 1_844_326
    live = np.memmap(paths[0], mode="r", dtype="<u8")
    low, _, tallest = heights.fourth_heights(live)
    discounts, sizes, tall, short = subset_tables(rows, samples, variance)
    whole = np.asarray(budget.floors)
    layers = heights.layered_credit(discounts, sizes, whole, DEVIATION)
    credits = {tick: envelope(discounts, tall, whole, short, tick)
               for tick in range(FIRST, LAST+1)}
    data = heights.Inventory(D(85), heights.SCREEN.DEBIT, low, tallest, D(budget.loss), layers)
    for k in (1_539_276, 1_554_825):
        print("Jobs, old and new discount bits per job", k, round(layers(k)/k, 3),
              round(credits[LAST](k)/k, 3))
    scenarios = (("layers", {LAST: layers}), ("subset", credits),
                 ("field", credits), ("terminal", credits))
    for density in (D(1), D(".99")):
        raw = margin.order.plans(density, budget.loss, fees)
        normal = margin.choices(raw, budget, rows, slopes, fees)
        report("uniform", normal, raw, density, funding, uniform, low)
        previous = normal
        for label, methods in scenarios:
            revised = adjusted(raw, data, density, methods, reference, label, fees)
            plans = margin.choices(revised, budget, rows, slopes, fees)
            saved = [old.jobs-new.jobs for old, new in zip(previous, plans, strict=True)]
            if label == "terminal":
                assert max(saved) <= 0
            else:
                assert min(saved) >= 0
            print(label, "incremental jobs avoided, min, max, zero counts",
                  min(saved), max(saved), saved.count(0))
            benchmark = terminal if label == "terminal" else control
            report(label, plans, revised, density, funding, benchmark, low)
            previous = plans
    print("Independent subset credits checked", reference.cache_info())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep the exposure and accounting checks enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("paths", type=Path, nargs=3, help="40-bit live z and both rank files")
    with ctx.workprec(224), localcontext() as context:
        context.prec = 70
        run(parser.parse_args().paths)
