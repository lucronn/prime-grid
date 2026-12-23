"""Offline M+B or F+B timing gate against the adopted S+B discovery campaign.

Pass one arm's verified (passed, worst, peak, setup, fees) per independent
run. The caller checks identities, arithmetic, digests and timing recounts.
A single pass qualifies for confirmation. The price assumes the paired
speed transfers to complete mixed intervals at the original delivery odds.
"""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction as F

from flint import ctx

import gfn_family_ordinal_price as campaign


def validate(sample):
    if not isinstance(sample, tuple) or len(sample) != 5:
        raise ValueError("Expected one exact timing recount per run")
    passed, ratio, peak, setup, fees = sample
    if type(passed) is not bool or not isinstance(fees, tuple) or len(fees) != 3:
        raise ValueError("Expected a timing decision and publication, restore and redraw fees")
    if any(not isinstance(x, F) or x <= 0 for x in (ratio, peak, setup, *fees)):
        raise ValueError("Expected positive rational measurements")
    if any((x * 10**6).denominator != 1 for x in (setup, *fees)):
        raise ValueError("Setup and boundary milliseconds must represent whole nanoseconds")


def fits_price_keys(table, rate, tariff):
    """Check signed 64-bit discounts before subtracting them from positive rank keys."""
    menu = campaign.menu
    anchor = menu.unit(298, 1, rate)
    original = campaign.fees.reductions(table, 5)
    _, publish, restore, redraw = campaign.increments(tariff, 5)
    largest_fee = largest_discount = 0
    for group, (draws, exports, _, _) in table.items():
        extra, shift = divmod(group, 10)
        unused = (318 * 684 - exports) * publish + (318 * 683 - draws) * redraw
        unused += (1 - extra) * restore
        largest_fee = max(largest_fee, int(original[group]) + unused * campaign.TICK)
        unit = menu.unit(316 + extra - 2 * shift, 2 * shift - 1, rate)
        largest_discount = max(largest_discount, (anchor - unit) * campaign.TICK)
    return largest_fee + largest_discount < 1 << 63


def evaluate_runs(*samples):
    """Require strict savings over both original and fee-matched S+B at all yields."""
    if not __debug__:
        raise RuntimeError("Enable campaign accounting checks")
    if not samples:
        print("No verified timing. Static instruction savings receive zero price credit.")
        return False
    for sample in samples:
        validate(sample)
    with localcontext() as context, ctx.workprec(224):
        context.prec = 60
        timing, rate, tariff = campaign.offer(samples)
        base = campaign.PLANS[D(1)]
        assert base.score == D(".500089126765061")
        assert campaign.CONTROLS[D(1)] == "93490.705158"
        assert campaign.coverage.M == 1_047_024
        print("S+B conditional T4-years, jobs, grants, modeled delivery",
              campaign.CONTROLS[D(1)], base.jobs, base.grants, base.score)
        if not timing:
            print("At least one trial failed its paired timing or inclusive cost gate.")
            return False
        if rate >= campaign.RATE:
            print("The worse of the paired rate and absolute peak cannot reduce S+B costs.")
            return False

        with redirect_stdout(None):
            table = campaign.fees.check_counts()
        exact = fits_price_keys(table, rate, tariff)
        if not exact:
            print("Discounts exceed the replay key budget. Using bounds for all feasible lists.")
        # Bound both the repeated pilot and the distinct primary schedule.
        # The matched control pays these same fees and the older mixed rate.
        passed = True
        for density, plan in campaign.PLANS.items():
            print("Yield, jobs, grants, modeled delivery", density, plan.jobs, plan.grants, plan.score)
            for reserve in (1, 5):
                lo, hi = campaign.price_bounds(table, plan, rate, tariff, reserve)
                print("Reserve ms, range of extra T4-years", reserve, float(lo), float(hi))
                if lo >= 0:
                    print("Added fees consume the saving on every eligible list.")
                    return False
                passed &= hi < 0
            if not exact:
                # The published controls are rounded to six decimal places.
                # Here lo and hi refer to the distinct lists (5 ms reserve).
                old = F(campaign.CONTROLS[density])
                err = F(1, 2_000_000)
                matched = campaign.price_bounds(table, plan, campaign.RATE, tariff, 5)
                print("Conditional historical, matched and trial T4-year intervals",
                      *(tuple(float(x) for x in (old + a - err, old + b + err))
                        for a, b in ((0, 0), matched, (lo, hi))))
        if exact:
            # Re-optimize the public lists at all three rates/tariffs, retaining
            # fallback spans, retry premiums, verification and independent proof.
            passed = campaign.replay(table, rate, tariff)
        print("Price gate", passed, "independent runs", len(samples))
        if passed and len(samples) == 1:
            print("A second independent trial is required for confirmation.")
        return passed


def self_test():
    """Reconstruct the historical campaign and exercise a synthetic favorable pair."""
    setup, *fees = campaign.TARIFF
    first = True, F(".99"), F(5), setup, tuple(fees)
    second = True, F(".98"), F("5.23"), F(205), (F(13), F(161), F(35))
    with redirect_stdout(None):
        assert not evaluate_runs()
        assert not evaluate_runs(first, (False, *second[1:]))
        assert not evaluate_runs(first, (True, F(1), *second[2:]))
        assert not evaluate_runs(first, (True, F(".98"), campaign.RATE, *second[3:]))
        assert not evaluate_runs(first, (*second[:4], (F(1000), F(161), F(35))))
        assert evaluate_runs((True, F(".8"), F(4), *second[3:]))
        assert campaign.offer((first, second)) == (True, F("5.23"), (F(205), F(13), F(161), F(35)))
    print("Synthetic trials only. No measured price change.")
    assert evaluate_runs(first, second)
    print("Timing, ratio, peak, boundary, pilot and distinct price gates checked")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable campaign accounting checks")
    self_test()
