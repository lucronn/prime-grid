"""Price deeper shared screens on the ascending shift-four GFN list.

The fixed-list comparison preserves the 79-bit discovery model. The
alternative resized lists assume the per-survivor rate scales by b/79
and that each prefix retains a mean fraction of at least .466 * 79/b.
"""

from contextlib import redirect_stdout
from dataclasses import dataclass, replace
from decimal import Decimal as D, ROUND_CEILING, localcontext
from functools import cache
from math import floor

import gfn_progression_marks as marks
from gfn_cell_budget import BOUNDARY, MIXED, PLAIN, YEAR, budget, carry, prior, tariff
from gfn_shift_four import ENDS, PLAN, valuation_limits


BANDS = range(73, 87)
DEPTHS = range(79, 87)
EARLY = D("58.675")  # T4-years through 72 bits, rounded upward.
CAP_RISK = D("1e-10")


@dataclass(frozen=True)
class Projection:
    bits: int
    jobs: int
    retries: int
    slow_cap: int
    supply: D
    missing: D
    below: D
    score: D
    years_without_screen: D
    screen: D

    @property
    def total(self):
        return self.years_without_screen+self.screen


def project(bits, density, widths, baseline, bill, pairs, terminal):
    rate = density*bits/79
    supply = replace(PLAN, alpha=PLAN.alpha*79/bits)
    p = budget.models.prime_rate(rate)

    @cache
    def offer(n):
        return budget.cycle(n, rate, widths, baseline.old_price, supply)

    jobs = round(D(baseline.n)*79/bits)
    for _ in range(5):
        change = (budget.FLOOR-offer(jobs)[0])/(p*(1-p)**jobs)
        step = int(change.to_integral_value(rounding=ROUND_CEILING))
        if step == 0:
            break
        jobs += step
    score, cap, (retries, slow), missing, *_ = offer(jobs)
    below = offer(jobs-1)[0]
    mean = supply.alpha*supply.counts[-1]
    assert below < budget.FLOOR <= score and jobs <= mean
    for gap in budget.recovery.GAPS:
        assert 81*(jobs-gap) <= budget.recovery.slow_limit(jobs-gap)

    # Reprice the old width cap and terminal omissions on the same intended
    # list. Missing jobs can forfeit both the last side saving and four
    # plain blocks each. The original transfer credits the old boundary fee
    # before charging the higher measured fee on every slot.
    low, _ = valuation_limits(prior.phase.HIST, jobs)
    assert low == 4*jobs-prior.phase.HIST[0]
    saved, last = prior.order.savings(pairs, 4, "gates", jobs, terminal)
    revised = bill.primary(MIXED)-318*(BOUNDARY-prior.phase.UPDATED)
    revised -= 4*carry.L*(MIXED-PLAIN)+last
    credit = budget.transferred_discount(jobs, baseline.old_price, cap, revised, MIXED)
    # The common tariff includes all retries at the mixed rate, terminal
    # copies, independent replay and audit. Replace its entire old screen.
    years = bill.total(jobs, retries, 0, low, MIXED)-bill.screen
    years += (10-saved-credit)/YEAR
    return Projection(bits, jobs, retries, slow, mean, missing, below, score, years, D(0))


@cache
def plans():
    """Compute the arithmetic and probability checks once across timing scenarios."""
    with redirect_stdout(None):
        fees = carry.prices()
        bill = tariff(4, fees)
        _, pairs = prior.order.axis_histograms(4)
        early, _ = prior.phase.overhead.costs()
    assert early <= EARLY < early+D(".001")
    widths = [carry.HEIGHT-1-budget.order.length(16*d) for d in ENDS]
    results = {}
    for density in (D(1), D(".99")):
        with redirect_stdout(None):
            baseline = prior.phase.build(4, density, fees)
        sides = prior.order.savings(pairs, 4, "gates", baseline.n, fees[-1])
        reference = prior.price(baseline, 4, sides, MIXED, MIXED, PLAIN, BOUNDARY)
        rows = [project(b, density, widths, baseline, bill, pairs, fees[-1]) for b in DEPTHS]
        assert (rows[0].jobs, rows[0].retries) == (baseline.n, baseline.retries)
        assert abs(rows[0].years_without_screen+bill.screen-reference) < D("1e-40")
        if density == 1:
            assert round(reference, 6) == D("117183.784237")
        results[density] = reference, rows
    return results


def screen_prices(seconds_per_position):
    """Each b-bit band contains exactly 2**(b-25) raw k for q=2**24 k+1."""
    if set(seconds_per_position) != set(BANDS):
        raise ValueError("supply exactly one raw position price per bit from 73 through 86")
    years = EARLY
    prices = {}
    for b in BANDS:
        seconds = seconds_per_position[b]
        if not isinstance(seconds, D) or not seconds.is_finite() or seconds < 0:
            raise ValueError(f"band {b} needs finite nonnegative Decimal seconds per raw k")
        years += (1 << (b-25))*seconds/YEAR
        prices[b] = years
    return prices


def survivor_cap(jobs, removal):
    """Upper tail of the surviving count, conditional on the 79-bit list."""
    start = 1 << 55
    increment = D(jobs)/start
    excess = D(255)*jobs*(jobs-1)/(start-1)
    mean = jobs*removal
    log_risk = -CAP_RISK.ln()
    shift = increment*log_risk/3
    deviation = shift+(shift**2+2*log_risk*(mean+excess)).sqrt()
    assert 0 < deviation < mean
    cap = floor(jobs-mean+deviation)

    def bound(count):
        delta = count-jobs+mean
        assert 0 < delta <= mean
        return (-delta**2/(2*(mean+excess+increment*delta/3))).exp()

    assert bound(cap+1) <= CAP_RISK < bound(cap)
    return cap, bound(cap+1)


def fixed_list(screens):
    """Skip exact composite hits. Keep original checkpoints, retries and proof charges."""
    with redirect_stdout(None):
        bill = tariff(4, carry.prices())
    cases = plans()
    debit = len(marks.DEPTHS)*(2*marks.RISK+len(cases)*CAP_RISK)
    assert PLAN.counts[-1] == marks.POPULATION and debit == D("4.4e-9")
    for density, (reference, rows) in cases.items():
        original = rows[0]
        n = original.jobs
        assert original.bits == 79 and original.below < budget.FLOOR <= original.score-debit
        print("Fixed density, original quota, retries, adjusted adjacent scores", density, n,
              original.retries, round(original.below-debit, 14), round(original.score-debit, 14))
        results = []
        for bits in marks.DEPTHS:
            removal = marks.clipped_bound(bits, n)
            cap, risk = survivor_cap(n, removal)
            blocks, _ = valuation_limits(prior.phase.HIST, cap)
            assert blocks == 4*cap-879_313
            core = bill.total(cap, original.retries, 0, blocks, MIXED)-bill.screen
            total = core+screens[bits]
            print("Fixed bits, removal lower, cap, overflow upper, core, screen, total",
                  bits, removal, cap, float(risk), round(core, 6), round(screens[bits], 6),
                  round(total, 6))
            results.append((total, bits, cap))
        total, bits, cap = min(results)
        same_depth = original.years_without_screen+screens[79]
        print("Fixed best bits, quota reduction, improvement from depth, total saved, %, speedup",
              bits, n-cap, round(same_depth-total, 6), round(reference-total, 6),
              round(100*(1-total/reference), 6), round(reference/total, 8))
        print("Fixed gate", density, cap < n and total < D(".99")*reference)


def study(seconds_per_position):
    """Return projections indexed by Decimal density then integer screen depth.

    Prices are all-in Decimal seconds per raw position including premiums.
    A cheaper 79-bit measurement and a deeper screen are compared separately.
    """
    if not __debug__:
        raise RuntimeError("enable the quota and pricing checks")
    with localcontext() as ctx:
        ctx.prec = 60
        screens = screen_prices(seconds_per_position)
        results = {}
        for density, (reference, rows) in plans().items():
            priced = {r.bits: replace(r, screen=screens[r.bits]) for r in rows}
            results[density] = priced
            print("Density, old 79-bit T4-years", density, round(reference, 8))
            print("Bits, jobs, total/slow retry caps, mean supply floor, missing upper,"
                  " adjacent scores, non-screen, screen and total T4-years")
            for row in priced.values():
                print(row.bits, row.jobs, row.retries, row.slow_cap,
                      round(row.supply, 3), round(row.missing, 4),
                      round(row.below, 13), round(row.score, 13),
                      round(row.years_without_screen, 6), round(row.screen, 6), round(row.total, 6))
            best = min(priced.values(), key=lambda r: r.total)
            print("Best bits, jobs saved, years saved by 79-bit repricing and by depth",
                  best.bits, priced[79].jobs-best.jobs,
                  round(reference-priced[79].total, 6), round(priced[79].total-best.total, 6))
            print("Total years saved, percent, speedup", round(reference-best.total, 6),
                  round(100*(1-best.total/reference), 6), round(reference/best.total, 8))
        return results


if __name__ == "__main__":
    with localcontext() as context:
        context.prec = 60
        print("Hypothetical million raw k/s, density, best bits, jobs saved,"
              " screen, total, saved T4-years, percent, speedup")
        for rate in (1, 5, 10, 20, 50, 100):
            with redirect_stdout(None):
                table = study({b: D(1)/(rate*10**6) for b in BANDS})
            for density, rows in table.items():
                old = plans()[density][0]
                best = min(rows.values(), key=lambda row: row.total)
                print(rate, density, best.bits, rows[79].jobs-best.jobs, round(best.screen, 6),
                      round(best.total, 6), round(old-best.total, 6),
                      round(100*(1-best.total/old), 6), round(old/best.total, 8))
