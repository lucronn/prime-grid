"""Bound complete physical GFN work after the exact 44-bit census, at fixed intended odds."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D, ROUND_FLOOR, localcontext
from itertools import accumulate, pairwise
from math import floor

import gfn_progression_gram as gram
import gfn_progression_price as price
from gfn_cell_budget import MIXED, PLAIN, YEAR, budget, carry, prior, tariff
from gfn_progression_holdout import SURVIVORS
from gfn_shift_four import ENDS, PLAN


RECOVERY = budget.recovery
DEBIT = D("2e-8")
WORST = D(".278581776")/(1 << 22)


def early_cap(count, removal):
    """Upper-tail cap for a fixed group, with uniform predictive variance .517 times size."""
    if count < gram.MIN_EARLY:
        return count
    step = D(count)/(1 << 20)
    variance = D(".517")*count
    mean = count*(1-removal)
    level = -price.CAP_RISK.ln()
    z = step*level/3
    cap = floor(mean+z+(z*z+2*level*variance).sqrt())
    delta = cap+1-mean
    assert mean < cap < count
    assert delta**2 > 2*level*(variance+step*delta/3)
    return cap


def groups(removal, survival):
    """Whole-population counts allow a bound even when screening changes the order."""
    assert min(SURVIVORS) >= gram.MIN_EARLY
    assert (1+D(34_912)/((1 << 20)-1))/2 <= D(".517")
    margins = [survival*m-PLAN.alpha*size
               for size, m in zip(PLAN.counts, SURVIVORS, strict=True)]
    assert min(margins) > 0 and PLAN.variance == 1
    print("Minimum mean prefix margin", round(min(margins), 5))

    tails = [SURVIVORS[-1]-n for n in SURVIVORS[:-1]]
    # The original 40-bit histogram also covers any rows struck through 44 bits.
    low = list(accumulate(prior.phase.HIST[:5]))
    assert sum(prior.phase.HIST) == PLAN.counts[-1] == gram.POPULATION
    tests = sum(n >= gram.MIN_EARLY for n in tails+low)
    assert 15*gram.RISK+(tests+4)*price.CAP_RISK <= DEBIT
    suffixes = [early_cap(n, removal) for n in tails]
    valuations = [early_cap(n, removal) for n in low]
    print("Suffix caps and low-valuation caps", suffixes, valuations)
    return suffixes, valuations


def discounts(jobs, widths, suffixes, valuations):
    """Simultaneous lower bounds on width and extra plain-block counts."""
    width = jobs*widths[-1]
    for (high, low), cap in zip(pairwise(widths), suffixes, strict=True):
        assert high >= low >= 0
        width += (high-low)*max(0, jobs-cap)
    blocks = 3*jobs+sum(max(0, jobs-cap) for cap in valuations)
    return width, blocks


def revised_recovery(n, paid, density, fill, gross):
    """Keep original checkpoints and bound every incident pressure by actual charged volume."""
    retries, slow = RECOVERY.capacities(paid, RECOVERY.PAIRED)
    limits = (retries+5000, slow)
    p = budget.models.prime_rate(density)
    shortest = p*RECOVERY.height.HEIGHT/RECOVERY.height.MINIMUM
    previous = D(1)
    delivered = D(0)
    for gap in RECOVERY.GAPS:
        work = min(n-gap, paid)
        assert 81*work <= RECOVERY.slow_limit(work)
        risk = RECOVERY.pressure(work, RECOVERY.PAIRED, limits, D(1))[0]
        assert 0 <= risk <= previous
        probability = RECOVERY.prefix_floor(n, gap, p, shortest, fill, gross)
        delivered += (previous-risk)*probability
        previous = risk
    net = delivered-RECOVERY.RESIDUAL-budget.TAIL-D("1e-19")-DEBIT
    assert net >= budget.FLOOR
    return limits, net


def study():
    rates = {}
    for b in gram.DEPTHS:
        removal, survival = gram.bounds(b, gram.OBSERVED[b])
        rates[b] = removal.quantize(D("1e-12"), rounding=ROUND_FLOOR)
        if b == 79:
            suffixes, valuations = groups(rates[b], survival)
    widths = [carry.HEIGHT-1-budget.order.length(16*d) for d in ENDS]
    with redirect_stdout(None):
        fees = carry.prices()
        bill = tariff(4, fees)
    # For fewer than the capped jobs the lower-bound discounts may shrink.
    # The charge is increasing even at the steepest possible discount slope.
    assert bill.primary(MIXED) > MIXED*widths[0]+(3+len(valuations))*carry.L*(MIXED-PLAIN)
    for density, (original, rows) in price.plans().items():
        with redirect_stdout(None):
            base = prior.phase.build(4, density, fees)
        n = rows[0].jobs
        assert n == base.n and gram.MIN_LATE <= n <= SURVIVORS[-1]
        prior_score, _, _, _, _, fill, gross = budget.cycle(n, density, widths, base.old_price, PLAN)
        assert prior_score == rows[0].score
        print("Density and original quota", density, n)
        old_core = {}
        new_core = {}
        for bits in (82, 83):
            old, _ = price.survivor_cap(n, price.marks.clipped_bound(bits, n))
            old_blocks, _ = price.valuation_limits(prior.phase.HIST, old)
            old_core[bits] = bill.total(old, base.retries, 0, old_blocks, MIXED)-bill.screen
            cap, risk = price.survivor_cap(n, rates[bits])
            (retries, slow), score = revised_recovery(n, cap, density, fill, gross)
            width, blocks = discounts(cap, widths, suffixes, valuations)
            new_core[bits] = bill.total(cap, retries, width, blocks, MIXED)-bill.screen
            old_at_cap, _ = price.valuation_limits(prior.phase.HIST, cap)
            count_only = bill.total(cap, base.retries, 0, old_at_cap, MIXED)-bill.screen
            shaped = bill.total(cap, base.retries, width, blocks, MIXED)-bill.screen
            print("Bits, cap, risk, retries, slow, net score", bits, cap, float(risk),
                  retries, slow, round(score, 15))
            print("Width and block credits, non-screen years", width, blocks, round(new_core[bits], 6))
            print("Years saved from jobs, width/blocks, retries", round(old_core[bits]-count_only, 6),
                  round(count_only-shaped, 6), round(shaped-new_core[bits], 6))

        for multiplier in (D("1.25"), D("2.50")):
            prices = price.screen_prices({b: WORST*multiplier for b in price.BANDS})
            prior_total = min(cost+prices[b] for b, cost in old_core.items())
            totals = {b: cost+prices[b] for b, cost in new_core.items()}
            best = min(totals, key=totals.get)
            total = totals[best]
            print("Multiplier, old fixed, new 82 and 83, best", multiplier, round(prior_total, 6),
                  round(totals[82], 6), round(totals[83], 6), best)
            for name, reference in (("fixed", prior_total), ("original", original)):
                print(name, "saving, percent, speedup", round(reference-total, 6),
                      round(100*(1-total/reference), 6), round(reference/total, 9))
            assert prior_total-total >= 300


def verify_timing():
    from gfn_progression_replay import PILOT, replay

    with redirect_stdout(None):
        worst = max(replay(PILOT), replay("8ef042f72cb44c8c82ed59a4e4f17b99"))
    assert worst == WORST
    print("Both T4 receipts verified, seconds per raw position", worst)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--receipts", action="store_true", help="verify both local T4 archives")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("enable verification before pricing")
    with localcontext() as context:
        context.prec = 60
        if args.receipts:
            verify_timing()
        study()
