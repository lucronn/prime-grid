"""Cost of one more bit and a continuous-depth ceiling on savings for the two GFN rectangles."""

from contextlib import redirect_stdout
from dataclasses import replace
from decimal import Decimal as D, localcontext
from functools import cache

import gfn_disjoint_grid as one
import gfn_phase_transfer as phase
import gfn_shift_four as four
import gfn_symmetric_budget as budget
from gfn_matched_overhead import costs
from gfn_symmetric_budget import BOUNDARY, MIXED, PLAIN, YEAR, carry, recovery


STEPS = 64
OLD = {
    1: (("99995.96", "114643.44", "116197.54", "114491.53", "116043.53"),
        ("100987.45", "115781.89", "117351.71", "115629.85", "117197.56")),
    4: (("100449.12", "114548.19", "115964.04", "114398.42", "115812.41"),
        ("101447.32", "115688.99", "117119.00", "115538.84", "116966.98")),
}
RECENT = (phase.M, phase.ADVERSE)


@cache
def tariffs():
    with redirect_stdout(None):
        fees = carry.prices()
        old_mixed, old_plain = budget.archived_rates()["paired"]
    initial, retry, _, _, original, _, terminal = fees
    primary = initial-original+MIXED*carry.MIXED+PLAIN*carry.PLAIN+318*BOUNDARY
    assert primary > MIXED*budget.height.SPAN
    fixed = 7200+100*YEAR+41*(3_045_904+3*terminal)+164*carry.window_price(terminal)
    fixed += D("1.05")*3*terminal*recovery.TERMINAL
    # Remove the old full slow arithmetic and the per-retry terminal copies.
    common = retry-D("1.05")*(3*terminal+carry.SPAN*old_plain)
    assert common > 0 and old_plain > old_mixed > 0
    return fees, primary, fixed, common, old_mixed, old_plain


def invoice(shift, n, discount, price):
    fees, primary, fixed, common, old_mixed, old_plain = tariffs()
    low, high = four.valuation_limits(phase.HIST, n) if shift == 4 else (0, 0)
    if shift == 4:
        assert low == 4*n-phase.HIST[0] and high == 5*n+1_518_301
    retries, slow = recovery.capacities(n, recovery.PAIRED)
    amount = fixed+retries*common
    intervals = D("1.05")*retries
    excess = D("1.05")*carry.SPAN*(old_plain-old_mixed)*slow
    archived = amount+n*primary-discount+high*carry.L*(PLAIN-MIXED)
    archived += intervals*(BOUNDARY+carry.SPAN*old_mixed)+excess
    other = fees[0]-fees[4]
    peak_job = other+carry.MIXED*phase.M+carry.PLAIN*phase.P+318*phase.UPDATED
    peak = amount+n*peak_job+intervals*(phase.UPDATED+carry.SPAN*phase.M)
    schedule = phase.ListPrice(price+peak/YEAR, other, n, retries, discount, primary, low, high)
    for mixed in RECENT:
        job = peak_job+carry.MIXED*(mixed-phase.M)
        assert job > 9*carry.L*(mixed-phase.P)+mixed*budget.height.SPAN
    recent = [schedule.bill(m, phase.P, width=w) for w in (False, True) for m in RECENT]
    return (price+archived/YEAR, *recent)


def quota(shift, widths, price, rate, supply, depth):
    fees, primary, *_ = tariffs()
    law = replace(supply, alpha=supply.alpha*79/depth)
    effective = rate*depth/79
    p = budget.models.prime_rate(effective)
    n = int(D(1_654_000)/effective)

    @cache
    def run(jobs):
        return budget.cycle(jobs, effective, widths, primary, law)

    for _ in range(6):
        step = (budget.FLOOR-run(n)[0])/(p*(1-p)**n)
        n += int(step.to_integral_value(rounding="ROUND_CEILING"))
    score, cap, (retries, _), lost, _, _, _ = run(n)
    assert run(n-1)[0] < budget.FLOOR <= score
    assert all(81*(n-g) <= recovery.slow_limit(n-g) for g in recovery.GAPS)
    result = invoice(shift, n, n*primary-cap, price)
    if depth == 79:
        with redirect_stdout(None):
            base, peak, jobs, attempts = budget.quote(
                widths, price, rate, budget.JOINT[int(rate < 1)], fees, supply=law, include_matched=True)
        assert (n, retries) == (jobs, attempts)
        steps = n*carry.MIXED+D("1.05")*retries*carry.SPAN
        worst = peak+steps*(phase.ADVERSE-phase.M)/YEAR
        virtual = invoice(1, n, n*primary-cap, price)[:3]
        assert all(abs(a-b) < D("1e-40") for a, b in zip(virtual, (base, peak, worst), strict=True))
    print("Depth, supply, jobs, retries, lost, adjacent scores", depth, law.alpha*law.counts[-1],
          n, retries, round(lost, 4), round(run(n-1)[0], 12), round(score, 12))
    return n, result


def envelope(shift, widths, price, rate, supply, slope, bills):
    # Even with no incident losses, the gross score must pay all flat debits.
    required = budget.FLOOR+recovery.RESIDUAL
    # A finite positive series is a lower bound on -log(1-required).
    goal = sum(required**i/i for i in range(1, 97))
    first = budget.models.prime_rate(rate)
    credit = supply.alpha*sum(c*(x-y) for c, x, y in zip(
        supply.counts[:-1], widths[:-1], widths[1:], strict=True))
    assert slope*(2**7-1) > max(bills[79])
    best = [(D("Infinity"), 0)]*len(bills[79])
    for i in range(7*STEPS):
        lo, hi = 79+D(i)/STEPS, 79+D(i+1)/STEPS
        # Use -log(1-p) <= p/(1-p) to make the bound rational.
        height = budget.height.HEIGHT
        bound = (79*(goal/first-credit/height)/hi-goal)/(1+D(widths[-1])/height)
        n = int(bound-D("1e-30"))
        assert 1_500_000 < n < 1_680_000
        discount = MIXED*(n*widths[-1]+credit*79/lo)
        scale = 10**16
        factor = int(scale*2**(lo-79))
        assert factor**STEPS <= (scale**STEPS << i)
        charge = price+slope*(D(factor)/scale-1)
        lower = invoice(shift, n, discount, charge)
        for depth, bill in bills.items():
            if lo <= depth <= hi:
                assert all(x <= y for x, y in zip(lower, bill, strict=True))
        best = [min(old, (cost, lo)) for old, cost in zip(best, lower, strict=True)]
    for base, (lower, lo) in zip(bills[79], best, strict=True):
        gain = 100*(1-lower/base)
        print("Bin start, saving ceiling years and %", lo, round(base-lower, 5), round(gain, 6))
        assert gain < D(".5")


def compare(shift):
    if shift == 1:
        widths = [carry.MIXED-budget.order.length(d) for d in one.RANKS]
        price = budget.screen_price(12353, D(1), batches=2, axes=one.SIZE)
        supply = budget.FULL
    else:
        widths = [carry.HEIGHT-1-budget.order.length(16*d) for d in four.ENDS]
        price = budget.screen_price(14086, D(1), batches=3, axes=four.SIZE)
        supply = four.PLAN
        assert sum(phase.HIST) == supply.counts[-1]
    early, high = costs()
    slope = high*128/127
    same = (price-early)*128/127
    print("Shift, initial screen price, added residual, average", shift, round(price, 6),
          round(slope, 6), round(same, 6))
    print("Row order is archived, peaks, adverse, peaks with widths, adverse with widths")
    for rate, expected in zip((D(1), D(".99")), OLD[shift], strict=True):
        print("Density", rate)
        jobs, baseline = quota(shift, widths, price, rate, supply, 79)
        assert all(abs(x-D(y)) < D(".01") for x, y in zip(baseline, expected, strict=True))
        fewer, free = quota(shift, widths, price, rate, supply, 80)
        added = tuple(x+slope for x in free)
        print("Avoided tests", jobs-fewer)
        for old, new in zip(baseline, free, strict=True):
            print("79, maximum extra, residual 80, average 80, residual loss %",
                  *(round(x, 6) for x in (old, old-new, new+slope, new+same, 100*((new+slope)/old-1))))
        envelope(shift, widths, price, rate, supply, slope, {79: baseline, 80: added})


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all price and quota controls")
    with localcontext() as context:
        context.prec = 60
        compare(1)
        compare(4)
