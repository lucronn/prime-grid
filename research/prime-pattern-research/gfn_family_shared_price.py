"""Matched 82.6875-bit search budget for wider intervals and shared final scans."""

from contextlib import redirect_stdout
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from functools import cache
from math import floor

from flint import ctx
import numpy as np

import gfn_discovery_group_audit as audit
import gfn_discovery_group_price as group
import gfn_family_intervals as fees
import gfn_family_shared as scans
import gfn_family_shared_audit as four
from gfn_family_spacing import BASE, COMMON, MIXED, SECOND, SPAN, price, tune


WINDOWS = fees.WINDOWS
MENU = fees.menu
BLOCKS = MENU.blocks
GRID = BLOCKS.depth.GRID
YEAR = fees.YEAR
STRESS = F(21, 20)
SLOW = D("1.05")
DEPLOY = 3*86400
NS_YEAR = YEAR*10**6
CONTROLS = {D(1): "93490.705158", D(".99"): "94417.313549", D(".95"): "98319.794839"}


@dataclass(frozen=True)
class Policy:
    jobs: int
    grants: int
    slots: int
    earlier: int
    before: D
    score: D
    bounds: tuple


def delivery(size, density, inflation, target, repeat):
    laws = tuple(group.laws(size, inflation))
    count = COMMON//size
    single = 318-count*size
    probability = GRID.PROBABILITY*density*MENU.grid.BITS(WINDOWS)
    debit = GRID.DEBIT+D(3)/((WINDOWS << 22)-1)

    def hazard(law, n):
        u = law.repeat
        direct = count*law.overload+single*law.single
        paid = (count*size**2+single)*u*law.single/(1-u)
        return direct+paid+318*n*u**8

    def estimate(n):
        gross = (1-BLOCKS.loss(n)/n)*(1-(1-probability)**n)
        risk = max(hazard(law, n) for law in laws)+repeat+7*D(-22).exp()
        return gross*(1-risk)-debit

    base = fees.PLANS[density]
    lo = base.jobs
    hi = min(12*base.rank//25-BLOCKS.MARGIN, (lo//BLOCKS.BLOCK+1)*BLOCKS.BLOCK)
    assert estimate(lo) < target <= estimate(hi)
    while hi-lo > 1:
        mid = (hi+lo)//2
        if estimate(mid) < target:
            lo = mid
        else:
            hi = mid
    before, score = estimate(lo), estimate(hi)
    assert before < target <= score
    grants, slots, bounds = group.reserves(size, hi, laws, inflation)
    earlier = group.earlier_pairs(slots, repeat)

    # Independent inversion of the first-denial bounds on the integer lattice.
    check = tuple(audit.laws(size, inflation))
    assert audit.funding(size, hi, check) == (grants, slots)
    assert earlier == next(k for k in range(42)
                           if audit.exponent((slots+1)*repeat, k+1) >= 22)
    assert earlier <= 41 and min(bounds) >= 22
    return Policy(hi, grants, slots, earlier, before, score, bounds)


def cases():
    with redirect_stdout(None):
        repeat = group.pair.repeat_bound()
        _, target = MENU.grid.plans()
    high = tuple(audit.laws(3, SLOW))
    other = max(338*x.single+318*x.incident**8+(-audit.exponent(338*x.incident, 21)).exp()
                for x in high)
    assert abs(repeat-other) < D("1e-50")
    data = {}
    for density, base in fees.PLANS.items():
        jobs, grants, actual = MENU.grid.quota(WINDOWS, target, density)
        assert (jobs, grants, round(actual, 15)) == (base.jobs, base.grants, base.score)
        for rate in (D(1), SLOW):
            for size in scans.SIZES:
                policy = delivery(size, density, rate, actual, repeat)
                if size == 4:
                    for n, value in ((policy.jobs-1, policy.before), (policy.jobs, policy.score)):
                        assert abs(four.score(density, rate, n)-value) < D("1e-45")
                data[density, rate, size] = policy
    return data


@cache
def sampled():
    ranks = {rank for n, _, _ in MENU.prefix.quotas().values() for _, rank in MENU.prefix.limits(n)}
    assert len(ranks) == 22
    return ranks


def limits(jobs, density):
    deadlines = fees.coverage.deadlines(jobs, fees.PLANS[density].rank)
    total = 0
    for amount, rank in deadlines:
        total += amount
        assert rank in sampled() and 12*rank >= 25*(total+BLOCKS.MARGIN)
    assert total == jobs
    return deadlines


def sum_by_quota(keys, classes, density, quotas):
    """Forward exchange optimum, reusing identical early blocks across all quotas."""
    anchor, values, residual = fees.prior.prices(keys, classes, fees.prior.RATE)
    step = int(MENU.MIXED*MENU.TICK)
    assert len({int(values[np.argmax(classes == g)]) % step for g in residual}) == len(residual)
    available = np.ones(len(keys), dtype=bool)
    common = limits(min(quotas), density)
    subtotal = F(0)

    def amount(indices):
        counts = np.bincount(classes[indices], minlength=20)
        raw = F(BLOCKS.sum_keys(values[indices]), MENU.TICK)
        return raw-sum(int(counts[g])*r for g, r in residual.items())

    for count, rank in common[:-1]:
        pool = np.flatnonzero(available[:rank])
        ids = pool[np.argpartition(values[pool], -count)[-count:]]
        subtotal += amount(ids)
        available[ids] = False
    used = sum(count for count, _ in common[:-1])
    last = common[-1][1]
    pool = np.flatnonzero(available[:last])
    needed = max(quotas)-used
    top = pool[np.argpartition(values[pool], -needed)[-needed:]]
    ordered = top[np.argsort(values[top])[::-1]]
    result = {}
    for n in sorted(quotas):
        stops = limits(n, density)
        assert stops[:-1] == common[:-1] and stops[-1] == (n-used, last)
        result[n] = n*anchor+subtotal+amount(ordered[:n-used])
    return result


def tariff(policy, arithmetic, slow, *, integration=True):
    plan = MENU.grid.depth.Plan("shared", WINDOWS, policy.jobs, policy.grants, policy.score, D(0), D(0))
    charge = MENU.charge(plan, fees.prior.TARIFF, distinct=integration)
    extra = (slow-1)*STRESS*policy.grants*SPAN*MENU.MIXED
    return (slow*arithmetic+charge+extra)/YEAR


def bills(data, winners):
    with redirect_stdout(None):
        table = fees.check_counts()
    discount = fees.reductions(table, 5)
    pilot = fees.reductions(table, 1)
    keys, classes = fees.inventory()
    result = {}
    for slow in (F(1), STRESS):
        # Scale only primary and retry powers. Rounding down the discount
        # costs less than 1.05 ticks per job under the slow tariff.
        adjusted = np.array([floor(int(x)/slow) for x in discount], dtype=np.int64)
        reduced = keys-adjusted[classes]
        for d, base in fees.PLANS.items():
            rows = {(rate, g): v for (density, rate, g), v in data.items() if density == d}
            rows[D(1), 1] = base
            sums = sum_by_quota(reduced, classes, d, {p.jobs for p in rows.values()})
            for (rate, g), p in rows.items():
                work = sums[p.jobs]
                price_years = tariff(p, work, slow)
                lighter = tariff(p, work, slow, integration=False)
                assert price_years-lighter > F(p.jobs*int((discount-pilot).max()), MENU.TICK*YEAR)
                result[d, rate, g, slow] = price_years
                if g not in (1, 3, *winners):
                    continue
                stops = limits(p.jobs, d)
                anchor, values, _ = fees.prior.prices(reduced, classes, fees.prior.RATE)
                backwards = fees.coverage.ceilings(values, stops)
                up = anchor*p.jobs+F(backwards[1], MENU.TICK)
                assert 0 <= up-work < F(p.jobs, MENU.TICK)
                if g == 4:
                    check = F(four.cost(p, up, slow))
                    evaluated = price_years-delta(p, g, 3102, slow)
                    assert abs(check-evaluated-slow*(up-work)/YEAR) < F(1, 10**42)
                if slow == 1:
                    rate_ms = D(fees.prior.RATE.numerator)/fees.prior.RATE.denominator
                    _, replay = fees.coverage.budget(d, p.jobs, p.grants, WINDOWS, backwards, rate_ms)
                    setup = (D("204.122262")-fees.coverage.SETUP)*(p.jobs+SLOW*p.grants)
                    assert abs(F(replay+setup/YEAR)-(up-work)/YEAR-price_years) < F(1, 10**42)
                    if g == 1:
                        assert round(price_years, 6) == F(CONTROLS[d])
            print("Density, arithmetic factor, list sizes and baseline", d, float(slow),
                  len(sums), round(float(result[d, 1, 1, slow]), 9))
    return result


def delta(policy, size, width, slow, *, keep_all=False, extra_checks=False):
    """Year reduction compared with this controller's resized full individual bill."""
    saving = scans.saving(width, size, slow=slow)
    if extra_checks:
        saving -= F(size*(tune(width).loaded-BASE.loaded), 5)
    credit = policy.jobs*(COMMON//size)*saving
    charges = (scans.diagnosis(width, size)+1)*policy.grants + DEPLOY
    charges += (policy.slots+1)*group.pair.SECONDS
    release = 0 if keep_all else (82-2*policy.earlier)*F(group.pair.ORDINARY)
    return (credit+SECOND*(release-charges))/NS_YEAR


def standalone(base):
    return (price(BASE).cost-price(tune(scans.ALONE)).cost)*COMMON*base.jobs/NS_YEAR


def choose(data, choices, raw):
    nominal = raw[1, 1, 1, 1]
    print("Group, width, projected total, reduction, minimum vs standalone, 1584, triple,"
          " stressed standalone, stressed triple, fixed 2442")
    entries = []
    for g, width in choices.items():
        margins = []
        for (d, rate, size), p in data.items():
            if size != g:
                continue
            for slow in (F(1), STRESS):
                cost = raw[d, rate, g, slow]-delta(p, g, width, slow)
                fixed = raw[d, rate, g, slow]-delta(p, g, MIXED, slow)
                triple = raw[d, rate, 3, slow]-delta(data[d, rate, 3], 3, choices[3], slow)
                direct = raw[d, 1, 1, slow]-standalone(fees.PLANS[d])
                stress = raw[d, rate, g, slow]-delta(p, g, width, slow, keep_all=True, extra_checks=True)
                triple_stress = raw[d, rate, 3, slow]-delta(
                    data[d, rate, 3], 3, choices[3], slow, keep_all=True, extra_checks=True)
                common = raw[d, rate, g, slow]-delta(p, g, scans.ALONE, slow)
                margins.append((direct-cost, fixed-cost, triple-cost, direct-stress,
                                triple_stress-stress, common-cost))
        worst = tuple(map(min, zip(*margins, strict=True)))
        estimate = raw[1, 1, g, 1]-delta(data[1, 1, g], g, width, F(1))
        print(g, width, *(round(float(x), 7) for x in (estimate, nominal-estimate, *worst)))
        controls = [worst[0], worst[1], worst[3], worst[5]]
        if g > 3:
            controls.extend([worst[2], worst[4]])
        if min(controls) > F(1, 10**6):
            entries.append((estimate, g))
    return min(entries)


def main():
    print("Repeat ceiling s, independently counted group saving ns",
          four.repeat_seconds(), four.group_ns())
    assert four.group_ns() == scans.saving(3102, 4)
    data = cases()
    nominal = {g: (p.jobs, p.grants) for (d, r, g), p in data.items() if d == r == 1}
    choices = scans.search(nominal)
    raw = bills(data, (4, 5, 6))
    best, g = choose(data, choices, raw)
    w = choices[g]
    print("Selected", g, w, scans.shape(w), tune(w), "diagnosis s", scans.diagnosis(w, g))
    print("Separate and shared mask plans", *(scans.combined(w, g, k) for k in (False, True)))
    print("Required exponents", *(round(x, 8) for x in map(min, zip(*(p.bounds for p in data.values())))))
    for (d, r, size), p in data.items():
        if size != g:
            continue
        base = raw[d, 1, 1, 1]
        full = raw[d, r, g, 1]-delta(p, g, w, F(1))
        print("Yield, incident, jobs, tickets, slots, earlier, adjacent, price, saving",
              d, r, p.jobs, p.grants, p.slots, p.earlier,
              round(p.before, 18), round(p.score, 18), round(float(full), 9), round(float(base-full), 9))
    nominal = data[1, 1, g]
    impact = raw[1, 1, 1, 1]-best
    independent = standalone(fees.PLANS[1])
    at_old = raw[1, 1, 1, 1]-raw[1, 1, g, 1]+delta(nominal, g, MIXED, F(1))
    fixed = raw[1, 1, 1, 1]-raw[1, 1, g, 1]+delta(nominal, g, scans.ALONE, F(1))
    print("Cost increase resizing, standalone, grouping old, grouping fixed 2442, interaction",
          *(round(float(x), 9) for x in (raw[1, 1, g, 1]-raw[1, 1, 1, 1], independent,
                                        at_old, fixed, impact-independent-at_old)))
    retained = raw[1, 1, g, 1]-delta(nominal, g, w, F(1), keep_all=True)
    spans = nominal.jobs*(COMMON//g)*g
    charged = spans*(SPAN-scans.shape(w)[0])*fees.prior.RATE
    print("Retain full reserve, primary spans, improvement %, speed ratio, tie % and s/group",
          round(float(retained), 8), spans, round(float(impact*100/raw[1, 1, 1, 1]), 8),
          round(float(raw[1, 1, 1, 1]/best), 8), round(float(impact*100*YEAR/charged), 8),
          round(float(impact*YEAR*g/(1000*spans)), 7))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all price checks")
    with localcontext() as context, ctx.workprec(224):
        context.prec = 65
        main()
