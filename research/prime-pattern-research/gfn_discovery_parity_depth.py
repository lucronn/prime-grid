"""Reprice full, half and quarter windows on a common parity cohort."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction

import numpy as np
from flint import ctx

from gfn_aligned_octet_axes import harmonic
from gfn_aligned_octet_moment import supply_score
import gfn_discovery_boundary_receipt as boundary
from gfn_discovery_cadence_cost import HISTORICAL, S_PEAKS, VERIFIER
import gfn_discovery_odd_189_cost as odd
from gfn_discovery_ordinary_stress import RATES
from gfn_discovery_parity_extremes import active
from gfn_discovery_parity_grid import SIZE, clusters, screen
import gfn_discovery_parity_price as price
import gfn_discovery_parity_rates as rates


FULL = 234_858_361_249
EARLY = 1 << 26
YEAR = price.YEAR
GRID = price.grid
SCALE = D(2*SIZE)/5300
ORIGINAL = {D(1): 1_600_004, D(".99"): 1_616_168, D(".95"): 1_685_000}


def fourth(second, fourth_power, minimum):
    diagonal = Fraction(3*second**2+fourth_power, 16)
    return diagonal + Fraction(4652*second**2, 2*(minimum-1)**2)


def supply():
    columns, rows, live = active()
    masks = [int.from_bytes(row, "little") for row in np.packbits(live, axis=1, bitorder="little")]
    families, count, second, fourth_power = clusters(columns, rows, masks)
    assert (families, count, second, fourth_power) == (818_489, 3_692_511, 26_824_607, 3_630_021_647)
    moment = fourth(second, fourth_power, 1 << 19)
    assert moment <= fourth(28_105_598, 3_974_228_654, 1 << 18)

    draws = 1 << 20
    total_hazard = D(3_785_596*262144*43*18352)/(262143*draws)
    transferred = count*(-total_hazard/count).exp()
    assert transferred >= 1_700_000
    odd_rows = [(row.key//(row.d & -row.d), row.pair) for row in rows]
    bands, hits, upper = harmonic(columns, odd_rows, masks, seed=20261221981,
                                  draws=draws, depths=[82], exponent=27, first_band=19)[82]
    assert bands == 42 and (FULL << 22) < (5 << 58)
    assert (hits, upper) == (17_240, 18_223)
    for u in (upper-1, upper):
        assert (u-hits-hits*(D(u)/hits).ln() >= 27) == (u == upper)
    assert 4*(-D(27)).exp()+(-D(25)).exp() < D("1e-10")
    fresh = count*(-D(524288*bands*upper)/(524287*draws)).exp()
    mean = 1_740_000 if fresh >= 1_740_000 else 1_700_000
    print("Transferred, fresh, used mean, M4", round(transferred, 9), round(fresh, 9),
          mean, round(float(moment), 3))
    return columns, rows, mean, moment


def depth(windows):
    return 44 + D(windows).ln()/D(2).ln()


def delivery(jobs, probability, moment, mean, windows):
    score, retries, missing = supply_score(jobs, probability, moment, mean=mean)
    return score-D(3)/((windows << 22)-1), retries, missing


def crossing(density, mean, moment, windows, target):
    bits = depth(windows)
    probability = GRID.PROBABILITY*density*bits

    def evaluate(jobs):
        return delivery(jobs, probability, moment, mean, windows)

    guess = round(ORIGINAL[density]*depth(FULL)/bits)
    low, high = guess-256, min(guess+256, mean-1)
    if guess >= mean or evaluate(low)[0] >= target or evaluate(high)[0] < target:
        print("Unresolved within quota bracket", density, windows, guess)
        return None
    while high-low > 1:
        mid = (low+high)//2
        if evaluate(mid)[0] >= target:
            high = mid
        else:
            low = mid
    first, retries, shortage = evaluate(high)
    prior = evaluate(low)[0]
    assert prior < target <= first < evaluate(high+1)[0]
    print("Depth, jobs, retries, shortage, adjacent scores", round(bits, 9),
          high, retries, round(shortage, 9), round(prior, 14), round(first, 14))
    return high, retries


def late_bill(windows):
    return (windows-EARLY)*GRID.FEE*SCALE*D("1.25")/YEAR


def setup_stress(windows):
    batches = (windows-EARLY+63)//64
    return late_bill(windows)*D(500)/4800 + batches*D(".349272920")/YEAR


def budget(density, jobs, retries, windows, fees):
    initial, retry, fixed = fees
    overhead = (jobs*initial+retries*retry+fixed+3*86400)/YEAR
    screening = SCALE*(GRID.EARLY+(windows-EARLY)*GRID.FEE/YEAR)
    return price.Budget(density, jobs, retries, HISTORICAL[density], overhead, screening)


def totals(case, phases, hist, slowdown=D(1)):
    step_rates = tuple(rate*slowdown for rate in RATES)
    _, pilot_fee, integration_fee = rates.fees(case)
    unit, d = rates.largest(phases, *step_rates)
    assert d == 538
    pilot = case.arithmetic(case.jobs*unit, *step_rates)+pilot_fee
    integrated = rates.expensive(hist, case.jobs, *step_rates)
    full = case.arithmetic(integrated, *step_rates)+integration_fee
    return boundary.reprice(case, pilot, full, S_PEAKS)


def reference(density, fees, phases, hist):
    jobs = ORIGINAL[density]
    mean = D(".90")*32*4_701_323/depth(FULL) if density != D(".95") else D(1_700_000)
    moment = fourth(42_207_125, 8_699_330_681, 1024)
    probability = GRID.PROBABILITY*density*depth(FULL)
    target, starts, _ = delivery(jobs, probability, moment, mean, FULL)
    case = budget(density, jobs, starts, FULL, fees)
    years = max(totals(case, phases, hist))
    print("Historical density, score, cost", density, round(target, 15), round(years, 6))
    assert round(years, 6) == HISTORICAL[density]
    return target, mean, moment


def panel(density, mean, moment, phases, hist, fees):
    target, old_mean, old_moment = reference(density, fees, phases, hist)
    results = {}
    for denominator in (1, 2, 4):
        windows = (FULL+denominator-1)//denominator
        plan = crossing(density, mean, moment, windows, target)
        if plan is None:
            continue
        case = budget(density, *plan, windows, fees)
        pilot, integrated = totals(case, phases, hist)
        total = max(pilot, integrated)
        slow = max(totals(case, phases, hist, D("1.05")))+VERIFIER
        setup = setup_stress(windows)
        results[denominator] = total, total+setup, slow, slow+setup
        print("Windows, late years, pilot, integration, higher fee, slower steps, both",
              windows, *(round(v, 6) for v in (late_bill(windows), pilot, integrated,
                                               *results[denominator][1:])))
        if denominator == 2 and density == 1:
            p = GRID.PROBABILITY*D(".95")*depth(windows)
            score, _, _ = delivery(case.jobs, p, moment, mean, windows)
            print("Half, nominal quota at .95 density", round(score, 15))
    if 1 in results and 2 in results:
        delta = [a-b for a, b in zip(results[1], results[2], strict=True)]
        windows = (FULL+1)//2
        tie = 1-delta[0]/(late_bill(FULL)-late_bill(windows))
        print("Half savings by scenario, %, late multiplier at tie, s/window at tie",
              *(round(v, 6) for v in delta), round(100*delta[0]/results[1][0], 6),
              round(tie, 9), round(tie*GRID.FEE*SCALE*D("1.25"), 9))
        if density in (D(1), D(".99")):
            assert min(delta) > 0
            plan = crossing(density, old_mean, old_moment, windows, target)
            assert plan is not None
            legacy = budget(density, *plan, windows, fees)
            years = max(totals(legacy, phases, hist))
            print("Half with historical supply, years and saving", round(years, 6),
                  round(HISTORICAL[density]-years, 6))
        for fee in (D(".278581776"), GRID.FEE*SCALE):
            saving = (FULL-windows)*fee/YEAR-(late_bill(FULL)-late_bill(windows)-delta[0])
            print("Seconds/window, full minus half", round(fee, 9), round(saving, 6))
    return results


def relaxed(matched):
    original, arithmetic, _ = odd.PANEL[0]
    work = original-odd.EARLY_YEARS-odd.late(21, odd.B)
    control, bits = odd.optimum(work, 1., 21)
    assert abs(odd.grid(work, 1., 21)-control) < .001
    print("Relaxed parity, bits, gap to matched price", round(control, 6),
          round(bits, 9), round(control-matched, 6))
    amount = odd.cost(odd.R, odd.S, 15, 2, "split")+6*355*15*(1 << odd.S)
    trial = work+arithmetic*(amount/odd.reference(2)-1)
    for products in (15_364, 21_746):
        fee = odd.GATE*15_968/products
        price_189, depth_189 = odd.optimum(trial, fee, 15)
        assert abs(odd.grid(trial, fee, 15)-price_189) < .001
        print("Control products, k=15 depth, gaps vs full, half, relaxed parity", products,
              round(depth_189, 6), *(round(price_189-x, 6) for x in (original, matched, control)))


def audit():
    columns, rows, mean, moment = supply()
    with redirect_stdout(None):
        initial = screen(columns, rows)
        phases = price.phase_lengths(columns, rows, initial)
        fees = price.overheads(phases, price.terminal_price(columns, rows, initial))
        hist = rates.distinct_histogram(columns, rows, initial, phases)
        assert price.replacement(phases, FULL) == D(3)/((FULL << 22)-1)
    print("Initial, retry, fixed seconds", *fees)
    print("Early, late, setup stress increment", round(GRID.EARLY*SCALE*D("1.25"), 6),
          round(late_bill(FULL), 6), round(setup_stress(FULL), 6))
    nominal = panel(D(1), mean, moment, phases, hist, fees)
    for density in (D(".99"), D(".95")):
        panel(density, mean, moment, phases, hist, fees)
    if 2 in nominal:
        relaxed(float(nominal[2][0]))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the price and supply checks")
    with localcontext() as context, ctx.workprec(224):
        context.prec = 60
        audit()
