"""Reprice the fixed shift-four search using all three progression count samples."""

from contextlib import redirect_stdout
from decimal import Decimal as D, ROUND_FLOOR, localcontext

import gfn_progression_budget as conditioned
import gfn_progression_gram as gram
import gfn_progression_marks as marks
import gfn_progression_price as prices
import gfn_sign_pairs as paired


POOL_RISK = D("1e-10")
DEBIT = D("3.6e-8")


def trimmed_mass(bits):
    """The first and third streams cover the whole bands, the middle one is truncated."""
    turns, factor = gram.strata(False)
    assert len(turns) == 4 and [start for start, _ in turns] == [paired.START << j for j in range(4)]
    scale = D(len(turns)*gram.ALLOWED)/factor
    trials = marks.PROPOSALS+paired.TRIALS+gram.DRAWS
    hits = marks.OBSERVED[bits][0]+paired.OBSERVED[bits].accepted+gram.OBSERVED[bits][0]
    exposure = D(marks.PROPOSALS)/4+paired.TRIALS/paired.NORMALIZER+gram.DRAWS/scale
    lower = paired.kl_endpoint(trials, D(hits)/trials, False, POOL_RISK)*trials/exposure
    omitted = D(bits-79)*(paired.START % paired.WHEEL)/paired.START
    result = (lower-omitted).quantize(D("1e-14"), rounding=ROUND_FLOOR)
    print("Bits, accepted, total, full H lower, omission upper, trimmed lower",
          bits, hits, trials, round(lower, 15), omitted, result)
    return result


def study():
    assert conditioned.WORST == paired.WORST
    # Even a union over all nonempty subsets of the three count streams
    # fits. The conditioned study uses 15 sample tails, up to 12 groups
    # and four late caps. Both incumbent price comparisons are included.
    inventory_risk = 15*gram.RISK+16*prices.CAP_RISK
    assert inventory_risk <= conditioned.DEBIT
    assert D("1.48e-8")+inventory_risk+14*POOL_RISK+4*prices.CAP_RISK <= DEBIT
    with redirect_stdout(None):
        rates = {b: gram.bounds(b, gram.OBSERVED[b]) for b in gram.DEPTHS}
        certs = {b: paired.certificate(paired.OBSERVED[b]) for b in paired.DEPTHS}
        fees = prices.carry.prices()
        bill = prices.tariff(4, fees)
    early, survival = rates[79]
    grid = D("1e-12")
    suffixes, valuations = conditioned.groups(early.quantize(grid, rounding=ROUND_FLOOR), survival)
    masses = {b: trimmed_mass(b) for b in paired.DEPTHS}
    widths = [prices.carry.HEIGHT-1-prices.budget.order.length(16*d) for d in prices.ENDS]
    assert bill.primary(prices.MIXED) > (prices.MIXED*widths[0]
            +(3+len(valuations))*prices.carry.L*(prices.MIXED-prices.PLAIN))
    for density, (reference, rows) in prices.plans().items():
        n = rows[0].jobs
        with redirect_stdout(None):
            base = prices.prior.phase.build(4, density, fees)
            score, _, _, _, _, fill, gross = prices.budget.cycle(n, density, widths,
                                                                 base.old_price, prices.PLAN)
        assert score == rows[0].score and gram.MIN_LATE <= n <= conditioned.SURVIVORS[-1]
        print("Density, n", density, n)
        cores = {}
        for bits in paired.DEPTHS:
            cert = certs[bits]
            lower = (1-(-masses[bits]/2).exp())*(1-2*paired.POPULATION*cert.shortfall/n)
            pooled = lower.quantize(grid, rounding=ROUND_FLOOR)
            previous = rates[bits][0].quantize(grid, rounding=ROUND_FLOOR)
            assert pooled > max(previous, cert.lower(n, True))
            pair_cap, _ = prices.survivor_cap(n, cert.lower(n, True))
            blocks, _ = prices.valuation_limits(prices.prior.phase.HIST, pair_cap)
            pair_cost = bill.total(pair_cap, base.retries, 0, blocks, prices.MIXED)-bill.screen
            cores[bits] = {"paired": pair_cost}
            for label, removal in (("conditioned", previous), ("pooled", pooled)):
                cap, risk = prices.survivor_cap(n, removal)
                assert risk <= prices.CAP_RISK
                (retry, _), score = conditioned.revised_recovery(n, cap, density, fill, gross)
                if label == "pooled":
                    score -= DEBIT-conditioned.DEBIT
                assert score >= prices.budget.FLOOR
                width, plain = conditioned.discounts(cap, widths, suffixes, valuations)
                core = bill.total(cap, retry, width, plain, prices.MIXED)-bill.screen
                cores[bits][label] = core
                print(label, bits, removal, cap, retry, round(score, 14), width, plain, round(core, 6))
        for multiplier in (D("1.25"), D("2.50")):
            screens = prices.screen_prices({b: paired.WORST*multiplier for b in prices.BANDS})
            totals = {key: min((core[key]+screens[b], b) for b, core in cores.items())
                      for key in ("paired", "conditioned", "pooled")}
            new, best = totals["pooled"]
            paired_total = totals["paired"][0]
            previous = totals["conditioned"][0]
            print("Price, depth, paired, conditioned, pooled, saving vs conditioned, %, overall %, speed",
                  multiplier, best, *(round(x, 6) for x in (paired_total, previous, new, previous-new,
                                      100*(1-new/previous), 100*(1-new/reference), reference/new)))
            assert new < min(paired_total, previous)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the sample, quota and score checks")
    with localcontext() as context:
        context.prec = 60
        study()
