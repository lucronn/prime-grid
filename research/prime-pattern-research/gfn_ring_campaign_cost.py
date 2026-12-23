"""Price sustained GFN step and boundary timings on both 46-bit-conditioned campaigns."""

from contextlib import redirect_stdout
from dataclasses import replace
from decimal import Decimal as D, localcontext
from functools import cache
from itertools import accumulate, combinations_with_replacement

from flint import ctx

import gfn_inverse_price as campaign
import gfn_wave_valuation as valuation
from gfn_progression_budget import discounts


EXPECTED = (D("112812.853202"), D("113940.192066"))


@cache
def _plans():
    """Verify archived reference rates and fold every screen charge into each tariff."""
    if not __debug__:
        raise RuntimeError("enable receipt and pricing checks")
    with localcontext() as context, ctx.workprec(192), redirect_stdout(None):
        context.prec = 60
        valuation.certify()
        widths, _, suffixes, tails, _, upper = valuation.groups()
        # Count rows strictly below each level on the same 40-bit superset
        # and use the new 46-to-79 lifts for both sides of the valuation.
        hist = campaign.prior.phase.HIST
        lower = list(map(valuation.cap, accumulate(hist[:-1])))
        supply = valuation.supply
        tests = len(suffixes)+len(upper)+len(lower)+4
        assert 15*supply.gram.RISK+tests*supply.CAP_RISK <= campaign.conditioned.DEBIT
        assert widths[0]+(3+len(lower))*campaign.carry.L < campaign.carry.MIXED

        plans, reference, screen_gain = valuation.prices()
        cases = []
        for (case, extra), old, expected in zip(plans, valuation.PREVIOUS, EXPECTED, strict=True):
            assert case.high == valuation.upper_blocks(case.jobs, tails)
            assert round(case.price(*reference).total+extra-screen_gain, 6) == old
            width, low = discounts(case.jobs, widths, suffixes, lower)
            high = valuation.upper_blocks(case.jobs, upper)
            assert case.width < width and 3*case.jobs <= low <= high <= case.high
            bill = replace(case.bill, screen=case.bill.screen+extra-screen_gain)
            revised = replace(case, width=width, low=low, high=high, bill=bill)
            assert round(revised.price(*reference).total, 6) == expected
            cases.append(revised)
        assert tuple(case.density for case in cases) == (D(1), D(".99"))
        return tuple(cases), reference


def detail(mixed_ms, plain_ms, draw_ms=campaign.DRAW_MS, export_ms=campaign.EXPORT_MS):
    """Return two inclusive Cost records in T4-years, nominal first, then .99 density."""
    cases, _ = _plans()
    with localcontext() as context:
        context.prec = 60
        return tuple(case.price(mixed_ms, plain_ms, draw_ms, export_ms) for case in cases)


def prices(mixed_ms, plain_ms, draw_ms=campaign.DRAW_MS, export_ms=campaign.EXPORT_MS):
    """Return the two Decimal totals in T4-years for step and boundary fees in ms."""
    with localcontext() as context:
        context.prec = 60
        return tuple(cost.total for cost in detail(mixed_ms, plain_ms, draw_ms, export_ms))


def reference_rates():
    """Retain full receipt precision for the published cooperative step and boundary fees."""
    _, reference = _plans()
    return reference


def controls():
    """Check small extremal lists, both rate orders, retry charges and boundary fees."""
    checks = 0
    for entries in combinations_with_replacement(range(5), 5):
        lower = [sum(a < j for a in entries) for j in range(1, 5)]
        upper = [len(entries)-count for count in lower]
        for paid in range(len(entries)+1):
            _, low = discounts(paid, [0], [], lower)
            assert low == sum(3+a for a in entries[:paid])
            assert valuation.upper_blocks(paid, upper) == sum(3+a for a in entries[len(entries)-paid:])
            checks += 1
    print("Exact lower and upper block checks", checks)

    cases, reference = _plans()
    mixed, plain, draw, export = reference
    assert mixed < plain
    print("Reference ms", *reference)
    print("Densities, lower and upper block limits, width and screen years")
    for case in cases:
        print(case.density, case.low, case.high, case.width, round(case.bill.screen, 9))
    for label, m, p in (("reference", mixed, plain), ("swapped", plain, mixed),
                        ("tied", mixed, mixed)):
        costs = detail(m, p, draw, export)
        totals = prices(m, p, draw, export)
        print(label, "T4-years", *(round(x, 9) for x in totals))
        scaled = prices(m*D(".99"), p*D(".99"), draw, export)
        plus_draw = prices(m, p, draw+1, export)
        plus_export = prices(m, p, draw, export+1)
        for i, (case, cost) in enumerate(zip(cases, costs, strict=True)):
            assert cost.total == totals[i] and 0 < cost.phases < cost.total
            assert abs(cost.total-scaled[i]-D(".01")*cost.phases) < D("1e-40")
            # Evaluate both endpoints directly and choose the larger price.
            carry = campaign.carry
            base = case.jobs*(carry.MIXED*m+carry.PLAIN*p)-case.width*m
            moved = max(b*carry.L*(p-m) for b in (case.low, case.high))
            retry = campaign.PREMIUM*case.retries*carry.SPAN*max(m, p)
            assert abs(cost.phases-(base+moved+retry)/(1000*campaign.YEAR)) < D("1e-40")
            calls = 318*case.jobs+campaign.PREMIUM*case.retries
            for count, charged in ((683, plus_draw), (684, plus_export)):
                delta = calls*count/(1000*campaign.YEAR)
                assert abs(charged[i]-cost.total-delta) < D("1e-40")


if __name__ == "__main__":
    with localcontext() as context:
        context.prec = 60
        controls()
