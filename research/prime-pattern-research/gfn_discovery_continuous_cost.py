"""Stress the three funded parity schedules with connected standard-cadence timings."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext

from flint import ctx

import gfn_discovery_boundary_receipt as boundary
import gfn_discovery_ordinary_stress as stress
import gfn_discovery_parity_rates as rates


# Export, import and redraw maxima in ms from the checked boundary receipt.
PAST_PEAKS = (D("8.930090"), D("11.726976"), D("23.812536"))
MIXED, PLAIN = stress.RATES
# The 32-bit price grid's largest mixed count occurs at d = 538.
MAX_MIXED = 330_727_760
MIN_PLAIN = rates.N - 1


def pilot_slope(case, pilot):
    """Check the historical extremum against the full grid replay in stress.audit."""
    assert MIXED > PLAIN
    _, fees, _ = rates.fees(case)
    slope = (case.jobs * MAX_MIXED + case.repeat) / rates.YEAR_MS
    for increment in (0, 1):
        mixed = MIXED + increment
        primary = case.jobs * (MAX_MIXED * mixed + MIN_PLAIN * PLAIN)
        direct = case.arithmetic(primary, mixed, PLAIN) + fees
        assert abs(direct - pilot - increment * slope) < D("1e-40")
    return slope


def report(label, years):
    saving = 100 * (1 - years / stress.CAP)
    print(label, "T4-years, saved %, speedup, 10% intact",
          round(years, 6), round(saving, 6), round(stress.CAP / years, 6), saving >= 10)


def stress_cost(mixed, peaks):
    """Return prior, boundary-only and adverse T4-years by R density at fixed nominal V."""
    if not __debug__:
        raise RuntimeError("enable all replay and cost checks")
    if len(peaks) != 3 or any(not x.is_finite() or x <= 0 for x in (mixed, *peaks)):
        raise ValueError("expected positive finite mixed, export, import and redraw times")
    with localcontext() as context, ctx.workprec(224):
        context.prec = 60
        with redirect_stdout(None):
            schedules = stress.audit()
        charged = tuple(map(max, zip(PAST_PEAKS, peaks, strict=True)))
        adverse = max(MIXED, mixed)
        print("Fixed nominal V T4-years", stress.CAP)
        print("Combined export, import, redraw ms", *charged)
        print("Observed S, adverse mixed, fixed plain ms/step", mixed, adverse, PLAIN)
        results = {}
        for case, pilot, full in schedules:
            old = boundary.reprice(case, pilot, full, PAST_PEAKS)
            current = boundary.reprice(case, pilot, full, charged)
            assert old[0] >= old[1] and current[0] >= current[1] and current[0] >= old[0]
            # The pilot attains the maximum mixed length and pays all retries
            # at the mixed rate. No distinct list can grow faster when only
            # that rate increases, so the pilot stays the higher bill.
            slope = pilot_slope(case, pilot)
            total = current[0] + (adverse - MIXED) * slope
            print("R density", case.density, "T4-years per added mixed ms", round(slope, 9))
            report("Prior", old[0])
            report("Boundary only", current[0])
            report("Boundary and adverse mixed", total)
            for label, target in (("10% saving", D(".9") * stress.CAP), ("tie", stress.CAP)):
                limit = MIXED + (target - current[0]) / slope
                print("Mixed ms/step at", label,
                      round(limit, 9) if limit >= MIXED else "already below target savings at floor")
            results[case.density] = old[0], current[0], total
        return results


def self_test():
    # A lower export must retain its prior charge. One excess ms each
    # on the pilot import and redraw costs 684 ms per billed span.
    print("Synthetic S timing check")
    peaks = (D(7), boundary.IMPORT + 1, boundary.DRAW + 2)
    costs = stress_cost(MIXED + D(".1"), peaks)
    controls = (
        (D(1), 1_600_004, 3_187_193, D("99185.889962")),
        (D(".99"), 1_616_168, 3_219_315, D("100152.909303")),
        (D(".95"), 1_685_000, 3_356_100, D("104270.817340")),
    )
    for density, jobs, starts, expected in controls:
        prior, adjusted, adverse = costs[density]
        assert round(prior, 6) == expected
        spans = 318 * jobs + D("1.05") * starts
        steps = jobs * MAX_MIXED + D("1.05") * starts * (1 << 20)
        assert abs((adjusted - prior) * rates.YEAR_MS - 684 * spans) < D("1e-12")
        assert abs((adverse - adjusted) * rates.YEAR_MS - D(".1") * steps) < D("1e-12")
    print("Three archived prices and independent excess charges passed")


if __name__ == "__main__":
    self_test()
