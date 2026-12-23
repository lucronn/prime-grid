"""Price a cyclic random omission on overflow of the fixed 83-bit GFN list."""

from contextlib import redirect_stdout
from dataclasses import replace
from decimal import Decimal as D, localcontext, ROUND_FLOOR
from fractions import Fraction
from itertools import product
from math import comb
from time import process_time

from flint import arb, ctx

import gfn_inverse_price as campaign
from gfn_progression_budget import discounts, groups, revised_recovery


MIXED = D("6.450033048")
PLAIN = D("6.313053088")
OFFSET_RANGE = 1 << 128
START = 1 << 55
EXTRA_SECONDS = 86400


def retained(ranks, cap, draw):
    """Keep the order of survivors, including across a wrapped omission."""
    if cap < 0 or not 0 <= draw < OFFSET_RANGE:
        raise ValueError("invalid cap or offset word")
    size = len(ranks)
    if size <= cap:
        yield from ranks
        return
    start = draw % size
    for i, rank in enumerate(ranks):
        if (i-start) % size >= size-cap:
            yield rank


def selection_checks():
    checks = wraps = 0
    for n in range(1, 8):
        for flags in product(range(3), repeat=n):
            ranks = [i for i, label in enumerate(flags) if label]
            size = len(ranks)
            for cap in range(n+1):
                appearances = [0]*n
                for offset in range(max(1, size)):
                    kept = list(retained(ranks, cap, offset))
                    assert len(kept) == min(cap, size) and kept == sorted(set(kept))
                    for i in kept:
                        assert flags[i] and sum(j <= i for j in kept) <= min(i+1, cap)
                        appearances[i] += 1
                    if 2 in flags and offset > cap and flags.index(2) in kept:
                        wraps += 1
                    checks += 1
                assert all(appearances[i] == min(cap, size) for i in ranks)
    assert wraps > 0
    print("Selections and wrapped omissions retaining first prime", checks, wraps)


def law_checks():
    """Exhaust joint hit laws uniform on two masks and all caps on four rows."""
    cases = larger = smaller = 0
    n = 4
    masks = list(product((0, 1), repeat=n))
    for x, y in product(masks, repeat=2):
        # Independent draws from the two masks for each row have 2^n outcomes.
        independent = [sum(y[i] if pick[i] else x[i] for i in range(n)) for pick in masks]
        dependent = [sum(x), sum(y)]*(1 << (n-1))
        mean = Fraction(sum(dependent), n*len(dependent))
        assert mean == Fraction(sum(independent), n*len(independent))
        pairs = sum(comb(h, 2) for h in dependent)
        for cap in range(n+1):
            joint = sum(max(0, n-cap-h) for h in dependent)
            separate = sum(max(0, n-cap-h) for h in independent)
            equal = sum(max(0, n-cap-h)*comb(n, h)*mean**h*(1-mean)**(n-h)
                        for h in range(n+1))
            assert joint-separate <= pairs and separate <= len(independent)*equal
            cases += 1
            larger += joint > separate
            smaller += joint < separate
    assert larger and smaller
    print("Small laws, joint excess larger/smaller", cases, larger, smaller)


def binomial_excess(n, removal, cap):
    """Enclose E[(X-cap)+] by direct binomial masses and a geometric upper tail."""
    drop = arb(str(removal))
    keep = 1-drop
    j = cap+1
    assert n*keep < j < n
    log_mass = (arb(n+1).lgamma()-arb(j+1).lgamma()-arb(n-j+1).lgamma()
                +j*keep.log()+(n-j)*drop.log())
    mass = log_mass.exp()
    total = arb(0)
    while True:
        total += (j-cap)*mass
        ratio = (n-j)*keep/((j+1)*drop)
        assert ratio < 1
        mass *= ratio
        j += 1
        if mass < arb("1e-34"):
            tail = (n-cap)*mass/(1-ratio)
            assert tail < arb("1e-22")
            return total+arb(0, tail)


def overflow(n, removal, cap):
    excess = binomial_excess(n, removal, cap)
    replacement = arb(n)*(n-1+34912)/(2*(START-1))
    risk = (excess+replacement)/cap+arb(n)/OFFSET_RANGE
    # Round the entire ball outward on a score grid, including replacement and draw.
    ticks = (risk*10**20).ceil().unique_fmpz()
    assert ticks is not None and risk <= arb(ticks)/10**20
    return excess, D(int(ticks))/D(10**20)


def schedule_inputs():
    early, survival = campaign.gram.bounds(79, campaign.gram.OBSERVED[79])
    suffixes, valuations = groups(early.quantize(D("1e-12"), rounding=ROUND_FLOOR), survival)
    widths = [campaign.carry.HEIGHT-1-campaign.budget.order.length(16*d) for d in campaign.ENDS]
    mass = campaign.pool.trimmed_mass(83)
    cert = campaign.paired.certificate(campaign.paired.OBSERVED[83])
    return widths, suffixes, valuations, mass, cert.shortfall


def capped_plan(reference, inputs, n, removal, cap, fill, gross, debit=D(0)):
    """Recompute recovery and price credits on a capped late-screen survivor list."""
    widths, suffixes, valuations, _, _ = inputs
    excess, loss = overflow(n, removal, cap)
    (retries, slow), delivered = revised_recovery(n, cap, reference.density, fill, gross)
    score = delivered-(campaign.pool.DEBIT-campaign.conditioned.DEBIT)-loss-debit
    width, low = discounts(cap, widths, suffixes, valuations)
    _, high = campaign.valuation_limits(campaign.prior.phase.HIST, cap)
    revised = replace(reference, intended=n, jobs=cap, retries=retries, score=score,
                      width=width, low=low, high=high)
    return revised, slow, excess, loss


def price_list(reference, inputs, extra, start):
    widths, _, _, mass, shortfall = inputs
    n = reference.intended+extra
    assert campaign.gram.MIN_LATE <= n <= campaign.PLAN.alpha*campaign.PLAN.counts[-1]
    lower = (1-(-mass/2).exp())*(1-2*campaign.paired.POPULATION*shortfall/n)
    removal = lower.quantize(D("1e-12"), rounding=ROUND_FLOOR)
    with redirect_stdout(None):
        base = campaign.prior.phase.build(4, reference.density, campaign.carry.prices())
        _, _, _, lost, _, fill, gross = campaign.budget.cycle(
            n, reference.density, widths, base.old_price, campaign.PLAN)
    prior_cost = reference.price(MIXED, PLAIN).total
    print("Density, n, lower removal, shortage, score target",
          reference.density, n, removal, round(lost, 9), round(reference.score, 15))
    results = {}

    def compare(cap):
        if cap in results:
            return results[cap]
        revised, slow, excess, loss = capped_plan(reference, inputs, n, removal, cap, fill, gross)
        score = revised.score
        bill = revised.price(MIXED, PLAIN)
        cost = bill.total+D(EXTRA_SECONDS)/campaign.YEAR
        results[cap] = score, cost, bill
        print("Cap, retries, slow, binomial excess, loss, score, years",
              cap, revised.retries, slow, float(excess), loss, round(score, 15), round(cost, 9))
        return results[cap]

    floor = campaign.budget.FLOOR
    assert compare(start-1)[0] < floor <= compare(start)[0]
    cap = start
    if not extra:
        assert reference.score > compare(start)[0]
        lo, hi = start, reference.jobs-1
        # Search the interior for a passing upper bracket. At the old cap
        # there is no score margin left for even a very small omission loss.
        while lo+1 < hi:
            mid = (lo+hi)//2
            if compare(mid)[0] < reference.score:
                lo = mid
            else:
                hi = mid
        cap = hi
    while compare(cap)[0] < reference.score:
        cap += 1
        assert cap < reference.jobs
    score, cost, bill = compare(cap)
    assert compare(cap-1)[0] < reference.score <= score
    saving = prior_cost-cost
    assert saving >= (100 if extra else 0)
    print("Matched components plus one day", *(round(x, 9) for x in
          (bill.primary, bill.retries, bill.fixed, bill.screen)))
    print("Old, revised, saving, saved percent, speedup", *(round(x, 9) for x in
          (prior_cost, cost, saving, 100*saving/prior_cost, prior_cost/cost)))


def run():
    selection_checks()
    law_checks()
    with redirect_stdout(None):
        references = campaign.campaigns()
        inputs = schedule_inputs()
    pilots = ((1_577_258, 1_576_879), (1_593_232, 1_592_874))
    for case, (fixed, expanded) in zip(references, pilots, strict=True):
        price_list(case, inputs, 0, fixed)
        price_list(case, inputs, 190, expanded)
    start = process_time()
    ranks = range(1_670_831)
    for draw in (1, OFFSET_RANGE-1):
        selected = retained(ranks, 1_592_877, draw)
        assert sum(1 for _ in selected) == 1_592_877
    print("Two physical-size cyclic passes, CPU seconds", round(process_time()-start, 5))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable probability and budget checks")
    with localcontext() as decimal, ctx.workprec(192):
        decimal.prec = 60
        run()
