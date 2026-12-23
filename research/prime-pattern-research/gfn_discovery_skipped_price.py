"""Price matched standard (S) and skipped (K) timings on the half-window schedule."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from functools import cache

from flint import ctx

from gfn_discovery_boundary_receipt import reprice
from gfn_discovery_cadence_cost import S_PEAKS, guaranteed_steps
from gfn_discovery_ordinary_stress import RATES
import gfn_discovery_parity_depth as depth
import gfn_discovery_parity_grid as grid
import gfn_discovery_parity_price as parity
import gfn_discovery_parity_rates as rates


# Published half-window checks in gfn_discovery_parity_depth.md.
HISTORICAL = {D(1): D("98766.185452"), D(".99"): D("99745.414684"),
              D(".95"): D("103914.873398")}


@cache
def inputs():
    """Rebuild the 32-bit price envelope and reuse the published supply moments."""
    with localcontext() as decimal, ctx.workprec(224), redirect_stdout(None):
        decimal.prec = 60
        columns = grid.axis()
        rows = grid.select(columns)
        live = grid.screen(columns, rows)
        phases = parity.phase_lengths(columns, rows, live)
        fees = parity.overheads(phases, parity.terminal_price(columns, rows, live))
        hist = rates.distinct_histogram(columns, rows, live, phases)
        windows = (depth.FULL+1)//2
        moment = depth.fourth(26_824_607, 3_630_021_647, 1 << 19)
        schedules = []
        for density, expected in HISTORICAL.items():
            target, _, _ = depth.reference(density, fees, phases, hist)
            plan = depth.crossing(density, 1_740_000, moment, windows, target)
            assert plan is not None
            case = depth.budget(density, *plan, windows, fees)
            previous = max(depth.totals(case, phases, hist))
            assert round(previous, 6) == expected
            schedules.append((case, previous))
        return phases, hist, guaranteed_steps(phases), schedules


def bills(case, phases, hist, step_rates):
    """Recompute the most expensive multiplier, distinct list and slower retry phase."""
    unit, _ = rates.largest(phases, *step_rates)
    distinct = rates.expensive(hist, case.jobs, *step_rates)
    _, pilot_fee, integration_fee = rates.fees(case)
    return (case.arithmetic(case.jobs*unit, *step_rates)+pilot_fee,
            case.arithmetic(distinct, *step_rates)+integration_fee)


def price(ratios, means, peaks, setup_ms):
    """Return whether switching guaranteed full intervals saves at all three densities.

    Supply conservative K/S elapsed ratios and each arm's observed ms/step in
    mixed, plain order. Peaks are export, restore, redraw ms per arm. All inputs
    are Decimal. Charge extra K setup once per primary and premium-adjusted retry.
    """
    if not __debug__:
        raise RuntimeError("enable the schedule and price checks")
    if set(means) != {"S", "K"} or set(peaks) != {"S", "K"}:
        raise ValueError("expected means and peaks for S and K")
    for vector, width in ((ratios, 2), (means["S"], 2), (means["K"], 2),
                          (peaks["S"], 3), (peaks["K"], 3)):
        if len(vector) != width or not all(isinstance(v, D) and v.is_finite() and v > 0
                                           for v in vector):
            raise ValueError(f"expected {width} positive finite Decimal values")
    if not isinstance(setup_ms, D) or not setup_ms.is_finite() or setup_ms < 0:
        raise ValueError("expected nonnegative finite Decimal setup milliseconds")

    with localcontext() as decimal:
        decimal.prec = 60
        phases, hist, steps, schedules = inputs()
        standard = tuple(map(max, zip(RATES, means["S"], strict=True)))
        skipped = tuple(max(k, s*r) for k, s, r in zip(means["K"], standard, ratios, strict=True))
        s_peaks = tuple(map(max, zip(S_PEAKS, peaks["S"], strict=True)))
        k_peaks = tuple(map(max, zip(S_PEAKS, peaks["K"], strict=True)))
        combined = tuple(map(max, zip(s_peaks, k_peaks, strict=True)))
        # The same change on each primary preserves the S ranking and retry tariff.
        delta = sum(n*(k-s) for n, k, s in zip(steps, skipped, standard, strict=True))
        print("Calibrated S and K ms/step, mixed/plain", *standard, *skipped)
        print("S and K export/restore/redraw peak floors ms", *s_peaks, *k_peaks)
        print("Guaranteed K mixed/plain steps, extra setup ms", *steps, setup_ms)
        passed = True
        for case, previous in schedules:
            pilot, integrated = bills(case, phases, hist, standard)
            baseline = reprice(case, pilot, integrated, s_peaks)
            setup = (case.jobs+parity.PREMIUM*case.starts)*setup_ms/rates.YEAR_MS
            change = case.jobs*delta/rates.YEAR_MS+setup
            hybrid = reprice(case, pilot+change, integrated+change, combined)
            all_pilot, all_integrated = bills(case, phases, hist, skipped)
            sensitivity = reprice(case, all_pilot+setup, all_integrated+setup, k_peaks)
            base, total = max(baseline), max(hybrid)
            assert base >= previous
            better = total < min(previous, base)
            passed &= better
            print("Density, primaries, retry grants, setup T4-years",
                  case.density, case.jobs, case.starts, round(setup, 9))
            print("Historical S, matched S, guaranteed K, all-K sensitivity T4-years",
                  *(round(v, 6) for v in (previous, base, total, max(sensitivity))))
            print("Guaranteed K pilot/integration, matched years saved, %, speedup, pass",
                  round(hybrid[0], 6), round(hybrid[1], 6), round(base-total, 6),
                  round(100*(1-total/base), 6), round(base/total, 9), better)
        return passed


if __name__ == "__main__":
    for ratio, setup_ms in ((D(1), D(0)), (D(".98"), D(1))):
        print("Synthetic K/S timing ratio", ratio)
        means = {"S": (D(4), D(4)), "K": (4*ratio, 4*ratio)}
        peaks = {"S": S_PEAKS, "K": S_PEAKS}
        result = price((ratio, ratio), means, peaks, setup_ms)
        assert result == (ratio < 1)
