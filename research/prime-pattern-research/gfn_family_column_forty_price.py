"""Bound the conditional 130-round price from independently recounted sustained trials.

Call evaluate_runs(*samples) with the results of connected_recount.recount.
The caller verifies the builds, arithmetic and trial identities. Running this
file directly checks the price calculation on synthetic data only.
"""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from functools import cache
from math import ceil, floor

from flint import ctx

import gfn_family_column_bill_audit as audit
import gfn_family_column_coverage as coverage
import gfn_family_column_price as price


YEAR = audit.YEAR_MS
M = coverage.M
STAGED = audit.K * F(11_894_915_517, 12_102_613_775)
TARIFF = tuple(map(F, (coverage.SETUP, *coverage.PEAKS)))
# The two extrema in gfn_family_column_coverage.md, rounded to 10^-6 years.
ARCHIVE = {
    D(1): (F("93923.732479"), F("93913.879762")),
    D(".99"): (F("94854.922639"), F("94844.771077")),
    D(".95"): (F("98775.171389"), F("98765.258065")),
}


def fees(jobs, grants, tariff, reserve):
    """Setup and checkpoint milliseconds, including retry grants at the full premium."""
    setup, publish, restore, redraw = tariff
    retries = F(21, 20)*grants
    output = max(reserve, publish-F("7.853344"))
    refresh = max(reserve, redraw-F("23.203218"))
    per_span = max(restore, F("160.2131")) + 684*output + 683*refresh
    return (jobs+retries)*setup + (318*jobs+retries)*per_span


def history(density):
    if density == 1:
        # The independent forward sum used exact rational job prices.
        sums = (10294073580870992338935683993446554840, -10566861696401595836385578260215115200)
        previous = (audit.REPEATED, audit.DISTINCT)
        years = audit.bills(STAGED, TARIFF)
        nominal = tuple(cost + (F(new, 10**15*12_102_613_775) - F(old, 10**12))/YEAR
                        for cost, new, old in zip(years, sums, previous, strict=True))
        assert tuple(round(x, 6) for x in nominal) == ARCHIVE[density]
        return nominal, F(0)
    # The reverse sum rounded each additional discount down to a 10^-12 ms tick.
    error = F(1, 2_000_000) + F(price.PLANS[density].jobs, 10**12*YEAR)
    return ARCHIVE[density], error


def bounds(density, rate, tariff):
    """Enclose the two new maxima even if their maximizing lists change."""
    plan = price.PLANS[density]
    old, error = history(density)
    jobs = plan.jobs
    change = M*(rate-STAGED)/YEAR
    # Every list has 298..315 eligible mixed spans per job. The old pilot
    # maxima had 298 for nine blocks and 299 for every later nominal slot.
    # The first fifteen deadlines are shared by all three densities.
    center = price.PLANS[D(1)]
    fixed = jobs if density == 1 else 1_500_000
    if density != 1:
        assert coverage.deadlines(jobs, plan.rank)[:15] == coverage.deadlines(center.jobs, center.rank)[:15]
    known = 298*900_000 + 299*(fixed-900_000)
    lower, upper, matched = [], [], []
    for cost, reserve in zip(old, (1, 5), strict=True):
        original = fees(jobs, plan.grants, TARIFF, reserve)
        revised = fees(jobs, plan.grants, tariff, reserve)
        assert revised >= original
        control = cost + (revised-original)/YEAR
        matched.append(control)
        # The previous maximizer is feasible after repricing. Its value
        # bounds the new maximum below, even when a different list wins.
        if reserve == 1:
            movement = known*change + (jobs-fixed)*min(298*change, 315*change)
            least = 298*jobs
        else:
            # Only the 18,669 + 18,777 cells at s=9 can use fewer than
            # 306 mixed spans. The distinct bill forbids repetitions.
            least = 298*jobs + 8*(jobs-37_446)
            movement = min(least*change, 315*jobs*change)
        lower.append(control-error+movement)
        upper.append(control+error+max(least*change, 315*jobs*change))
    return max(old)-error, max(matched)-error, lower, upper


@cache
def menu():
    with localcontext() as context, ctx.workprec(224):
        context.prec = 60
        plans, target = coverage.grid.plans()
        center = price.PLANS[D(1)]
        first = coverage.deadlines(center.jobs, center.rank)[:-1]
        assert len(plans) == 14 and len(first) == 15
        for plan in plans:
            assert plan.score >= target
            assert coverage.deadlines(plan.jobs, center.rank)[:-1] == first
        current, = (p for p in plans if p.windows == price.WINDOWS)
        assert (current.jobs, current.grants) == (center.jobs, center.grants)
        return plans, current


def marginal(rate):
    """Bound the final pilot block's maximum by discounting its original maximum."""
    old, new = coverage.grid.OLD, coverage.grid.NEW
    assert old[1] == new[1] == price.PLANS[D(1)].rank
    key, remainder = divmod(old[2]-new[2], old[0]-new[0])
    assert remainder == 0
    mixed, plain = map(F, price.blocks.RATES)
    original = price.blocks.ORIGIN*mixed + F(key, 10**12)
    discounts = [(b-2*s)*M*(mixed-rate) + (2*s-1)*coverage.P*(plain-F(price.blocks.K_RATES[1]))
                 for b in (316, 317) for s in coverage.SHIFTS]
    return original-max(discounts), original-min(discounts)


def other_costs(plan, tariff):
    """All pilot charges varying across the 14 cutoffs except primary arithmetic."""
    initial, restart, _ = map(F, price.prefix.FEES)
    fixed = 1000*(plan.jobs*initial + plan.grants*restart)
    retry = F(21, 20)*plan.grants*audit.SPAN*audit.ORIGINAL
    late = plan.windows-price.EARLY
    seconds = late*F(price.SCREEN_SECONDS)*F(25, 16) + ((late+63)//64)*F(price.BATCH_SECONDS)
    seconds += 86400*int((plan.windows << 22) > coverage.grid.depth.LOW)
    return fixed + retry + 1000*seconds + fees(plan.jobs, plan.grants, tariff, 1)


def cutoff(rate, tariff, lower, upper):
    """Bound regret at 82.6875 bits using the shared first 15 pilot deadlines."""
    plans, current = menu()
    start = other_costs(current, tariff)
    low, high = marginal(rate)
    gaps = []
    for plan in plans:
        if plan == current:
            continue
        count = plan.jobs-current.jobs
        difference = other_costs(plan, tariff)-start
        pilot_gap = (difference+min(count*low, count*high))/YEAR
        # Any rival's full price is at least its repeated price. The
        # current distinct branch can exceed its repeated price only by
        # the excess below. Common pilot uncertainty cancels exactly.
        gap = pilot_gap-max(0, upper[1]-lower[0])
        gaps.append((gap, coverage.grid.BITS(plan.windows)))
    return min(gaps)


def directed(value, rounding):
    """Keep the quoted interval inclusive after displaying nine places."""
    ticks = rounding(value*10**9)
    whole, fraction = divmod(abs(ticks), 10**9)
    return f"{'-' if ticks < 0 else ''}{whole}.{fraction:09d}"


def evaluate_runs(*samples):
    """Require a sustained timing pass and a strict saving at each density."""
    if not __debug__:
        raise RuntimeError("Enable the price checks")
    if not samples:
        raise ValueError("Expected a sustained timing recount")
    for passed, ratio, peak, setup, peaks in samples:
        if type(passed) is not bool or not isinstance(peaks, tuple) or len(peaks) != 3:
            raise ValueError("Expected timing gate and three boundary charges")
        for value in (ratio, peak, setup, *peaks):
            if not isinstance(value, (F, D)) or (isinstance(value, D) and not value.is_finite()) or value <= 0:
                raise ValueError("Expected finite positive rational or decimal measurements")
    passes, ratios, peaks, setups, charges = zip(*samples, strict=True)
    ratio, peak = F(max(ratios)), F(max(peaks))
    rate = max(STAGED*ratio, peak)
    observed = [(F(s), *map(F, c)) for s, c in zip(setups, charges, strict=True)]
    tariff = tuple(map(max, zip(TARIFF, *observed, strict=True)))
    print("Prior mixed, ratio-derived, absolute peak and billed ms/step",
          *map(audit.show, (STAGED, STAGED*ratio, peak, rate)))
    print("Setup, publish, restore, redraw ms", *map(audit.show, tariff))
    passed = all(passes)
    for density in ARCHIVE:
        old, matched, lower, upper = bounds(density, rate, tariff)
        total = max(upper)
        better = total < min(old, matched)
        passed &= better
        print("Yield", density, "historical and matched lower bounds", directed(old, floor), directed(matched, floor))
        print("Conditional T4-year interval", directed(max(lower), floor), directed(total, ceil),
              "pilot and distinct ceilings", *(directed(x, ceil) for x in upper))
        print("Minimum saved vs historical and matched years, historical %, speedup, price pass",
              *(directed(x, floor) for x in (old-total, matched-total, 100*(1-total/old), old/total)), better)
        if density == 1:
            gap, bits = cutoff(rate, tariff, lower, upper)
            print("14-cutoff comparison, nearest lower bound depth, maximum regret years, certified",
                  round(bits, 6), directed(max(F(0), -gap), ceil), gap > 0)
    print("Timing and fixed-cutoff price gates", passed)
    return passed


def self_test():
    same = (True, F(1), F(5), TARIFF[0], TARIFF[1:])
    faster = (True, F(99, 100), F(5), TARIFF[0], TARIFF[1:])
    adverse = (D("400"), D("300"), D("900"), D("600"))
    with localcontext() as context, redirect_stdout(None):
        context.prec = 60
        for density, plan in price.PLANS.items():
            case = price.blocks.depth.budget(density, plan.jobs, plan.grants, price.EARLY, price.prefix.FEES)
            for tariff in ((coverage.SETUP, *coverage.PEAKS), adverse):
                for reserve in (1, 5):
                    direct = price.boundary_ms(case, tariff[0], tariff[1:], reserve)
                    assert F(direct) == fees(plan.jobs, plan.grants, tuple(map(F, tariff)), reserve)
        old, matched, lower, upper = bounds(D(1), STAGED, TARIFF)
        assert old == matched == max(upper) == max(lower) and lower == upper
        gap, bits = cutoff(STAGED, TARIFF, lower, upper)
        assert round(bits, 6) == D("82.625") and 0 < gap <= F("1.036507")
        assert not evaluate_runs(same) and evaluate_runs(faster)
        assert not evaluate_runs(faster, (True, F(".98"), STAGED, *faster[3:]))
        assert not evaluate_runs(faster, (True, F(".98"), F(5), adverse[0], adverse[1:]))
        assert not evaluate_runs(faster, (False, *faster[1:]))
    print("Historical, cutoff, 1% improvement, absolute peak, adverse fees and timing gates checked")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the price checks")
    self_test()
