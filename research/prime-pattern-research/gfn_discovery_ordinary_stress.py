"""Hold incumbent cost fixed and stress parity yield and checkpoint charges."""

from contextlib import redirect_stdout
from decimal import Decimal as D, ROUND_CEILING, localcontext
from fractions import Fraction

from flint import ctx

import gfn_discovery_parity_grid as census
import gfn_discovery_parity_price as price
import gfn_discovery_parity_rates as rates
from gfn_aligned_octet_axes import harmonic
from gfn_aligned_octet_moment import supply_score


# Add one unit in the last printed place to the combined replay rates.
RATES = (D("5.451383687508"), D("5.423939039535"))
TARGET, CAP = price.SURVIVAL_CONTROL[D(1)]
MEAN_FLOOR = 1_700_000
JOBS = 1_685_000


def sign_sample(columns, rows, live):
    odd_rows = [(row.key // (row.d & -row.d), row.pair) for row in rows]
    draws = 1 << 20
    bands, count, upper = harmonic(columns, odd_rows, live, seed=20261221539,
                                   draws=draws, depths=[82], exponent=27)[82]
    assert bands == 51
    # Keep both original samples and this one inside the existing sampling debit.
    assert 2 * (-D(27)).exp() + (-D(25)).exp() < D("1e-10")
    for u in (upper - 1, upper):
        assert (u - count - count * (D(u) / count).ln() >= 27) == (u == upper)
    mass = D(bands * upper) / draws
    lower = sum(mask.bit_count() for mask in live) * (-1024 * mass / 1023).exp()
    print("New conditional mean lower", round(lower, 6), "required", MEAN_FLOOR)
    if lower < MEAN_FLOOR:
        raise SystemExit("Fresh sample failed the proposed supply floor")


def charges(case, phases, hist):
    _, pilot_fees, full_fees = rates.fees(case)
    largest, _ = rates.largest(phases, *RATES)
    pilot = case.arithmetic(case.jobs * largest, *RATES) + pilot_fees
    work = rates.expensive(hist, case.jobs, *RATES)
    full = case.arithmetic(work, *RATES) + full_fees
    cost = max(pilot, full)
    print("R density, pilot, integrated, saving vs nominal V %, speedup", case.density,
          round(pilot, 6), round(full, 6), round(100 * (1 - cost / CAP), 6), round(CAP / cost, 6))
    return pilot, full


def checkpoint_margin(case, pilot, full):
    # The two schedules already include 1 and 5 ms of excess respectively.
    slope = case.bridge(1) - case.bridge(0)
    intercept = max(pilot - slope, full - 5 * slope)
    keep = (D(".90") * CAP - intercept) / slope
    tie = (CAP - intercept) / slope
    print("Density, years per excess ms, total excess ms at 10% and tie",
          case.density, round(slope, 9), round(keep, 6) if keep >= 0 else "unattainable",
          round(tie, 6))
    for limit, budget in ((keep, D(".90") * CAP), (tie, CAP)):
        if limit < 0:
            assert intercept > budget
            continue
        for delta in (D("-.001"), D(".001")):
            extra = case.bridge(limit + delta)
            cost = max(pilot + extra - case.bridge(1), full + extra - case.bridge(5))
            assert (cost < budget) == (delta < 0)


def audit():
    with redirect_stdout(None):
        columns, rows, live, moments = census.study()
        phases, cases = price.budgets(columns, rows, live, moments)
        hist = rates.distinct_histogram(columns, rows, live, phases)
        initial, retry, fixed = price.overheads(phases, price.terminal_price(columns, rows, live))
    _, population, second, fourth = moments
    assert population == 4_701_323
    windows = int((D(2) ** (price.grid.DEPTH - 44)).to_integral_value(rounding=ROUND_CEILING))
    bits = 44 + D(windows).ln() / D(2).ln()
    assert windows == 234_858_361_249 and bits < 82
    debit = price.replacement(phases, windows)
    moment = Fraction(3 * second**2 + fourth, 16) + Fraction(4652 * second**2, 2 * 1023**2)
    mean = D(".90") * 32 * population / bits
    probability = price.grid.PROBABILITY * bits
    schedules = []
    for case in cases:
        score, starts, _ = supply_score(case.jobs, case.density * probability, moment, mean=mean)
        assert score - debit >= TARGET and starts == case.starts
        pilot, full = charges(case, phases, hist)
        assert max(pilot, full) < CAP
        checkpoint_margin(case, pilot, full)
        schedules.append((case, pilot, full))

    density = D(".95")
    p = probability * density
    original = cases[0]
    score, starts, _ = supply_score(original.jobs, p, moment, mean=mean)
    assert original.density == 1 and starts == original.starts
    print("Original quota at .95 density, net score", original.jobs, round(score - debit, 14))
    gross = 1 - (1 - p) ** int(mean)
    needed = int((D(".5").ln() / (1 - p).ln()).to_integral_value(rounding=ROUND_CEILING))
    assert 1 - (1 - p) ** (needed - 1) < D(".5") <= 1 - (1 - p) ** needed
    print("Original mean floored, .95 gross %, independent tests for 50%, gap",
          int(mean), round(100 * gross, 9), needed, needed - int(mean))

    sign_sample(columns, rows, live)
    score, starts, shortage = supply_score(JOBS, p, moment, mean=MEAN_FLOOR)
    overhead = (JOBS * initial + starts * retry + fixed + 3 * 86400) / price.YEAR
    case = price.Budget(density, JOBS, starts, CAP, overhead, cases[0].screen)
    print("Jobs, retries, expected shortage cap, net score, target",
          JOBS, starts, round(shortage, 6), round(score - debit, 14), TARGET)
    pilot, full = charges(case, phases, hist)
    checkpoint_margin(case, pilot, full)
    if score - debit < TARGET or max(pilot, full) >= CAP:
        raise SystemExit("Adverse yield missed the nominal delivery or cost target")
    schedules.append((case, pilot, full))
    return schedules


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    with localcontext() as context, ctx.workprec(224):
        context.prec = 60
        audit()
