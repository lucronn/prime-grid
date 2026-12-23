"""Compare two protected exit schedules at matched, calibrated T4 rates."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from functools import cache

from flint import ctx

from gfn_checks import SPAN, lengths
from gfn_discovery import MIXED, PLAIN
import gfn_discovery_boundary_receipt as boundary
import gfn_discovery_match_rates as match
import gfn_discovery_ordinary_stress as stress
import gfn_discovery_parity_rates as parity


S_PEAKS = (D("8.930090"), D("11.726976"), D("26.891851"))
F_PEAKS = (D("6.824372"), D("8.842411"), D("27.069290"))
# Retain extra digits from the 67,118.961061 ms ordinary reference
# so the 164-replay sensitivity rounds only after adding the primary bill.
VERIFIER = D("65.511538857672")
HISTORICAL = {D(1): D("99215.691838"), D(".99"): D("100183.012247"),
              D(".95"): D("104302.202337")}


def guaranteed_steps(phases):
    """Choose the same number of whole, single-phase intervals on every primary."""
    assert all(x >= 298*SPAN and y >= 2*SPAN-1 for x, _, y in phases.values())
    assert all(316*SPAN+PLAIN < x+y and z+y < 318*SPAN for x, z, y in phases.values())
    # Even a split tail leaves the first 298 full spans entirely mixed.
    # Discard the leading (possibly short) interval in every selected span.
    mixed = 298*((SPAN-1)//MIXED)*MIXED
    plain_blocks = (SPAN-1)//PLAIN
    # With r = total mod SPAN, r=0 or r>PLAIN leaves a full span
    # preceding the r steps. Together they fit inside the plain suffix.
    # For 1 <= r <= PLAIN that same span and remainder are repartitioned.
    for r in range(1, PLAIN+1):
        tail = tuple(lengths(SPAN+r, PLAIN))
        assert sum(tail) == SPAN+r <= 2*SPAN-1
        assert sum((size-1)//PLAIN for size in tail) >= plain_blocks
    plain = plain_blocks*PLAIN
    assert (mixed, plain) == (312_013_152, 1_048_234)
    return mixed, plain


@cache
def inputs():
    """Recover the audited .95 supply case and the nominal V tariff once."""
    with localcontext() as decimal, ctx.workprec(224), redirect_stdout(None):
        decimal.prec = 60
        schedules = stress.audit()
        phases, cases, hist, controls = match.inputs()
        assert [case for case, _, _ in schedules[:2]] == list(cases)
        assert cases[0].density == 1 and cases[0].cap == stress.CAP
        assert [case.density for case, _, _ in schedules] == list(HISTORICAL)
        for case, pilot, full in schedules:
            previous = max(boundary.reprice(case, pilot, full, S_PEAKS))
            assert round(previous, 6) == HISTORICAL[case.density]
        return phases, hist, schedules, controls[0], guaranteed_steps(phases)


def check_inputs(rates, peaks):
    for data, arms, width in ((rates, "SFV", 2), (peaks, "SF", 3)):
        if set(data) != set(arms) or any(len(data[arm]) != width for arm in arms):
            raise ValueError(f"expected {width} measurements for each of {arms}")
        if not all(isinstance(v, D) and v.is_finite() and v > 0
                   for values in data.values() for v in values):
            raise ValueError("expected positive finite Decimal timings")
    for arm, floor in (("S", stress.RATES), ("V", match.V_RATES)):
        if any(rate < bound for rate, bound in zip(rates[arm], floor, strict=True)):
            raise ValueError(f"{arm} rates below their historical calibration")


def price(rates, peaks):
    """Require a lower 50% budget at every density, including a slower F phase."""
    if not __debug__:
        raise RuntimeError("enable all replay and cost checks")
    check_inputs(rates, peaks)
    with localcontext() as decimal, ctx.workprec(224):
        decimal.prec = 60
        phases, hist, schedules, incumbent, steps = inputs()
        standard = rates["S"]
        # The same signed difference on each primary preserves the entire
        # ranking, including ties. Retries always use the slower S rate.
        delta = sum(n*(f-s) for n, f, s in zip(steps, rates["F"], standard, strict=True))
        unit, d = parity.largest(phases, *standard)
        s_peaks = tuple(map(max, zip(S_PEAKS, peaks["S"], strict=True)))
        hybrid_peaks = tuple(map(max, zip(s_peaks, F_PEAKS, peaks["F"], strict=True)))
        shifted = incumbent.years(*rates["V"])
        print("Fixed and matched nominal V T4-years", stress.CAP, round(shifted, 6))
        print("F steps mixed/plain, signed ms per primary, costliest d", *steps, round(delta, 6), d)
        print("S and hybrid export/import/redraw peaks ms", *s_peaks, *hybrid_peaks)
        passed = True
        for case, old_pilot, old_full in schedules:
            previous = max(boundary.reprice(case, old_pilot, old_full, S_PEAKS))
            _, pilot_fee, full_fee = parity.fees(case)
            work = parity.expensive(hist, case.jobs, *standard)
            pilot = case.arithmetic(case.jobs*unit, *standard)+pilot_fee
            full = case.arithmetic(work, *standard)+full_fee
            baseline = boundary.reprice(case, pilot, full, s_peaks)
            change = case.jobs*delta/parity.YEAR_MS
            hybrid = boundary.reprice(case, pilot+change, full+change, hybrid_peaks)
            base, total = max(baseline), max(hybrid)
            assert base >= previous
            better = total < min(base, previous, stress.CAP, shifted)
            passed &= better
            print("Density, historical S, S pilot/integration, hybrid pilot/integration T4-years",
                  case.density, *(round(x, 6) for x in (previous, *baseline, *hybrid)))
            for name, reference in (("S", base), ("historical S", previous),
                                    ("fixed V", stress.CAP), ("matched V", shifted)):
                print("Hybrid vs", name, "years saved, %, speedup",
                      round(reference-total, 6), round(100*(1-total/reference), 6),
                      round(reference/total, 9))
            print("Verifier sensitivity S/hybrid T4-years", round(base+VERIFIER, 6),
                  round(total+VERIFIER, 6), "primary cost gate", better)
        return passed


def self_test():
    print("Synthetic cadence timings only")
    mixed, plain = stress.RATES
    peaks = {"S": S_PEAKS, "F": F_PEAKS}
    rates = {"S": stress.RATES, "F": (mixed-D(".05"), plain+D(".1")), "V": match.V_RATES}
    assert price(rates, peaks)
    with redirect_stdout(None):
        assert not price(dict(rates, F=stress.RATES), peaks)
        # Even a very fast plain phase cannot offset this mixed slowdown.
        assert not price(dict(rates, F=(mixed+D(".02"), D(".01"))), peaks)
        # The costliest multiplier and the retry phase both switch.
        swapped = tuple(D(".85")*rate for rate in match.V_RATES)
        phases, _, _, _, _ = inputs()
        assert parity.largest(phases, *stress.RATES)[1] == 538
        assert parity.largest(phases, *swapped)[1] == 544
        assert price(dict(rates, S=swapped), peaks)
        # A matched saving can still miss the historical S ceiling.
        assert not price(dict(rates, S=(mixed+D(".1"), plain), F=stress.RATES), peaks)
        assert not price(rates, dict(peaks, F=(D(200), D(1), D(1))))
    print("Historical bills, gain, tie, phase loss, reversal, historical cap and peak checks passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the synthetic checks")
    self_test()
