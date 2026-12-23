"""Bound first-prime delivery risk and hard recovery budgets on price prefixes."""

from contextlib import redirect_stdout
from dataclasses import dataclass
from decimal import Decimal as D, ROUND_CEILING, localcontext
from functools import cache
from itertools import product
from math import comb

import numpy as np

import gfn_clipped_pool as pool
import gfn_clipped_recovery as recovery
import gfn_cost_order as aggregate
import gfn_doubled_order as grid
import gfn_height_gain as height
import gfn_prime_dependence as models
import gfn_survival_product as units
import gfn_valuation_order as order
from gfn_bases import DEBIT, FLOOR, YEAR, archived_rates
from gfn_discovery import ATTEMPTS, INTERVALS, binomial_tail


GAPS = (0, 250, 500, 1000, 2000, 4000, 10000, 25000, 50000, 100000,
        200000, 400000, 800000)
TERMINAL = 12000
RESIDUAL = models.DEBITS-2*pool.RISK
TINY = D("1e-70")
ONE = D(1)


def retry_tail(originals, retries, reserve, p, robbins):
    """Binomial upper bound at the first unaffordable incident count."""
    trials = originals+retries
    k = retries-reserve+1
    delta = k-trials*p
    if delta <= 0:
        return ONE
    if not robbins:
        exponent = delta**2/(2*(trials*p*(1-p)+delta/3))
        return max(TINY, (-exponent).exp())
    leading = binomial_tail(trials, p, k)
    coefficient = (D(trials)/(D("6.283185307179586")*k*(trials-k))).sqrt()
    coefficient *= (ONE/(12*trials)).exp()
    series = (k+1)*(1-p)/(k+1-(trials+1)*p)
    return min(ONE, max(TINY, leading*coefficient*series))


def prefix_floor(n, gap, p, shortest, fill, gross):
    suffix = 1-(1-gross)/(1-shortest)**gap
    chord = fill*(1-(1-p)**(n-gap))
    return max(suffix, chord)


def controls():
    tails = prefixes = 0
    for prob in (D(".01"), D(".20"), D(".43")):
        for trials in range(4, 30):
            tail = prob**trials
            for k in range(trials-1, 0, -1):
                tail += comb(trials, k)*prob**k*(1-prob)**(trials-k)
                for robbins in (True, False):
                    assert tail <= retry_tail(trials-k+1, k-1, 0, prob, robbins)
                    tails += 1

    # Directly sum the probability of a first success in each block.
    p, shortest = D(".02"), D(".04")
    n = 6
    for jobs in range(n+1):
        for rates in product((p, shortest), repeat=jobs):
            failure = ONE
            direct = D(0)
            cdf = [D(0)]
            for i in range(1, n+1):
                if i <= jobs:
                    direct += failure*rates[i-1]*(1-D((i+1)//2)/10)
                    failure *= 1-rates[i-1]
                cdf.append(1-failure)
            lower = D(0)
            previous = ONE
            for k in (6, 4, 2):
                risk = D(k//2)/10
                bound = prefix_floor(n, n-k, p, shortest, D(jobs)/n, cdf[-1])
                assert bound <= cdf[k]+D("1e-50")
                lower += (previous-risk)*bound
                previous = risk
                prefixes += 1
            assert lower <= direct+D("1e-50")
    print("Binomial tail and prefix controls", tails, prefixes)


def slow_limit(jobs):
    """Maximum slow original intervals using the complete shallow histogram."""
    remaining = jobs
    total = 65*jobs
    for a in reversed(range(len(aggregate.VAL_COUNTS))):
        take = min(aggregate.VAL_COUNTS[a], remaining)
        total += 8*a*take
        remaining -= take
    assert remaining == 0
    return total


def phase_controls(values):
    hist = np.bincount(np.bitwise_count((values & -values)-1))
    assert hist.tolist() == aggregate.VAL_COUNTS
    span = grid.SPAN
    assert grid.L == 8*span
    checks = 0
    for a in range(len(hist)):
        plain = (8+a)*grid.L-1
        low = height.MINIMUM-2-155-plain
        high = height.HEIGHT-2-plain
        assert 0 < (252-8*a)*span <= low < high
        critical = {low, high}
        for boundary in range(low//span, high//span+2):
            critical.update(boundary*span+j for j in (-1, 0, 1, 2))
        for mixed in critical:
            if low <= mixed <= high:
                intervals = (mixed+plain+span-1)//span
                assert intervals <= INTERVALS
                assert intervals-mixed//span <= 65+8*a
                checks += 1
    print("Phase boundaries and maximum valuation", checks, len(hist)-1)


@dataclass(frozen=True)
class Policy:
    pairs: int
    adjustment: int
    gaps: tuple
    robbins: bool = False
    phases: bool = False


FULL = Policy(45, 2642, (0,))
BLOCK = Policy(41, -1186, GAPS)
MASS = Policy(41, -1186, GAPS, True)
PAIRED = Policy(41, -1186, GAPS, True, True)


def capacities(n, plan):
    retries = pool.retry_limit(n, reserved=7*grid.SLOTS)+plan.adjustment
    if not plan.phases:
        return retries, retries
    demand = slow_limit(n)*(pool.ONE.exp()-1)
    slow = int(demand.to_integral_value(rounding=ROUND_CEILING))+10000
    assert TERMINAL < slow < retries
    return retries, slow


def pressure(k, plan, caps, scale):
    retries, slow = caps
    reserve = (ATTEMPTS-1)*plan.pairs
    alternatives = []
    for mean, severity in ((pool.ONE*scale, 1), (pool.TWO*scale, 2)):
        p = 1-(-mean).exp()
        first, blocked, _, overflow = recovery.pressure(k, retries, plan.pairs, mean, severity)
        total = retry_tail(INTERVALS*k, retries, reserve, p, plan.robbins)
        terminal = retry_tail(k, TERMINAL, reserve, p, plan.robbins)
        restricted = D(0)
        if plan.phases:
            restricted = retry_tail(slow_limit(k), slow, reserve, p, plan.robbins)
        risk = first+blocked+overflow+total+terminal+restricted
        alternatives.append((min(ONE, risk), severity, total, terminal, restricted))
    return max(alternatives)


def delivery(n, p, fill, gross, plan, caps, scale=ONE):
    shortest = p*height.HEIGHT/height.MINIMUM
    previous = ONE
    result = D(0)
    worst = None
    for gap in plan.gaps:
        row = pressure(n-gap, plan, caps, scale)
        risk = row[0]
        if gap == 0:
            worst = row
        assert 0 <= risk <= previous
        lower = prefix_floor(n, gap, p, shortest, fill, gross)
        result += (previous-risk)*lower
        previous = risk
    assert result <= gross
    return result, worst


def compare(rate, old_n, old_years, menu, census, mixed, premium, retry, fixed, terminal, phase_discount):
    law = models.sign_law(rate)
    p = models.prime_rate(rate)
    terms = height.height_terms(p, mixed)
    cut = 222 if rate == 1 else 223
    mean = models.ALPHA*grid.LIVE
    generic = (fixed-3600-100*YEAR-41*3045904)/(82+2*grid.SLOTS)
    assert pool.upward(generic) == D("5753913.594923")

    @cache
    def packed(n):
        budget, extra, _ = menu.charge(n, law)
        fill = 1-(extra+order.hinge(n, mean, models.VARIANCE))/n
        prefix, _, best = height.profile(menu, n, budget, census, cut)
        gross = (1-(1-p)**n)*fill+height.bonus(n, p, prefix, terms, best[0], premium, mixed)
        return budget, fill, gross

    def original(n):
        budget, _, gross = packed(n)
        cap = pool.retry_limit(n, reserved=7*grid.SLOTS)
        years = (budget+retry*cap+fixed+order.ORDER_FEE)/YEAR+aggregate.SCREEN
        return gross-models.DEBITS-models.TAIL, years

    @cache
    def quote(n, plan, debit, scale=ONE):
        budget, fill, gross = packed(n)
        caps = capacities(n, plan)
        delivered, worst = delivery(n, p, fill, gross, plan, caps, scale)
        retries, slow = caps
        total = budget+retry*retries+fixed+order.ORDER_FEE
        total += 2*(plan.pairs-grid.SLOTS)*generic
        total -= D("1.05")*(3*terminal*(retries-TERMINAL)+phase_discount*(retries-slow))
        years = total/YEAR+aggregate.SCREEN
        return delivered-debit-models.TAIL, years, caps, gross-delivered, worst

    previous, reference = original(old_n)
    assert original(old_n-1)[0] < FLOOR <= previous and round(reference, 2) == old_years
    print("Rate, original quota and price", rate, old_n, round(reference, 8))
    figures = {}
    for name, plan, debit in (("full", FULL, RESIDUAL), ("block", BLOCK, RESIDUAL),
                              ("mass", MASS, RESIDUAL), ("paired", PAIRED, RESIDUAL),
                              ("one", PAIRED, RESIDUAL-DEBIT)):
        n = old_n-4700 if debit == RESIDUAL else old_n-14200
        for _ in range(3):
            change = (FLOOR-quote(n, plan, debit)[0])/(p*(1-p)**n)
            n += int(change.to_integral_value(rounding=ROUND_CEILING))
        before = quote(n-1, plan, debit)[0]
        at, years, caps, loss, worst = quote(n, plan, debit)
        assert before < FLOOR <= at and reference-years > 300
        figures[name] = years
        print(name, n, *caps, round(before, 13), round(at, 13), round(years, 8),
              "saved, %, speedup", round(reference-years, 8), round(100*(1-years/reference), 7),
              round(reference/years, 9))
        print("Incident loss, worst block, law, total/terminal/slow cap risks",
              float(loss), float(worst[0]), worst[1], *map(float, worst[2:]))
        if name == "paired":
            print("Budget, fill, gross, maximum slow originals",
                  *(round(x, 14) for x in packed(n)), slow_limit(n))
            lo, hi = 0, 2000
            while hi-lo > 1:
                mid = (lo+hi)//2
                if quote(n, plan, debit, 1+D(mid)/1_000_000)[0] >= FLOOR:
                    lo = mid
                else:
                    hi = mid
            assert quote(n, plan, debit, 1+D(lo)/1_000_000)[0] >= FLOOR
            assert quote(n, plan, debit, 1+D(hi)/1_000_000)[0] < FLOOR
            print("Incident mean ppm, last pass and next failure", lo, hi)
    assert figures["mass"]-figures["paired"] > 10
    print("Phase credit, active-family credit", round(figures["mass"]-figures["paired"], 8),
          round(figures["paired"]-figures["one"], 8))


def run():
    assert RESIDUAL == D(".0030042202") and (INTERVALS, ATTEMPTS) == (318, 8)
    controls()
    with redirect_stdout(None):
        mixed, plain = grid.two_term_rates()
        _, retry, fixed, _, _, _, terminal = grid.prices()
        paired_mixed, paired_plain = archived_rates()["paired"]
        values, _, bins, menu, check_retry, check_fixed = units.price_inputs()
    assert (retry, fixed) == (check_retry, check_fixed)
    assert (paired_mixed, paired_plain) == (D(".006161534"), D(".006309055"))
    assert terminal == D("23.796211")
    phase_controls(values)
    census = height.inventory(values, bins, mixed)
    del values, bins
    phase_discount = grid.SPAN*(paired_plain-paired_mixed)
    print("Retry, terminal copy, phase difference", retry, terminal, phase_discount)
    for args in ((ONE, 1659085, D("110115.26")), (D(".99"), 1675855, D("111200.93"))):
        compare(*args, menu, census, mixed, grid.L*(plain-mixed), retry, fixed, terminal, phase_discount)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with localcontext() as context:
        context.prec = 60
        run()
