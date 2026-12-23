"""Price actual distinct primary lists at both boundary tariffs, keeping retry costs."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from math import floor, gcd

import numpy as np
from flint import ctx

import gfn_family_column_coverage as coverage
import gfn_family_column_forty_cutoffs as menu
from gfn_family_column_price import PLANS, WINDOWS

RATE = menu.STAGED * F(5_902_312_256, 5_929_925_049)
TARIFF = (F("204.122262"), *menu.TARIFF[1:])
CAPACITIES = {
    316: (1_250_730, 636_982, 330_946, 148_295, 123_364, 18_669),
    317: (551_149, 272_807, 133_415, 71_361, 47_220, 18_777),
}


def capacity_bounds():
    """Bound repricing from the published totals alone, before reading the inventory."""
    n = PLANS[D(1)].jobs
    groups = [(b-2*s, count) for b, counts in CAPACITIES.items()
              for s, count in zip(menu.SHIFTS, counts, strict=True)]

    def extreme(descending):
        total = 0
        left = n
        for spans, count in sorted(groups, reverse=descending):
            used = min(count, left)
            total += used*spans
            left -= used
        assert left == 0
        return total

    # The only non-decimal summand in the historical centered total was
    # the staged mixed price for spans above the common 298 per job.
    numerator = -10_566_861_696_401_595_836_385_578_260_215_115_200
    denominator = 12_102_613_775
    weight = 5_386_190_571_241_010 * 11_894_915_517 * menu.M
    divisor = gcd(weight, denominator)
    assert numerator % divisor == 0
    period = denominator // divisor
    residue = (numerator//divisor * pow(weight//divisor, -1, period)) % period
    old_spans = 298*n + residue
    least, most = extreme(False), extreme(True)
    assert old_spans-period < least <= old_spans <= most < old_spans+period
    plan = PLANS[D(1)]
    original = menu.bounds.history(D(1))[0][1]
    setup = (TARIFF[0]-menu.TARIFF[0])*(n+F(21, 20)*plan.grants)
    change = menu.M*(menu.STAGED-RATE)
    print("Feasible mixed-span bounds and prior maximizing count", least, most, old_spans)
    return tuple(original+(setup-spans*change)/menu.YEAR for spans in (old_spans, least))


def prices(keys, groups, rate, fallback=False):
    """Sort in ticks and reconstruct exact prices with a per-class correction."""
    # Move the common origin for the fallback to keep all differences
    # and all centered price keys inside the signed 64-bit range.
    anchor = menu.unit(298, 1, rate) + (3_000_000 if fallback else 0)
    ticks = np.zeros(20, dtype=np.int64)
    residual = {}
    residues = set()
    step = int(menu.MIXED*menu.TICK)
    for b in CAPACITIES:
        for s in menu.SHIFTS:
            group = s + 10*(b-316)
            mixed = menu.STAGED if fallback and s == 9 else rate
            unit = menu.unit(b-2*s, 2*s-1, mixed)
            exact = (anchor-unit)*menu.TICK
            discount = floor(exact)
            ticks[group] = discount
            residual[group] = (exact-discount)/menu.TICK
            plain = (2*s*menu.SPAN-1)*(menu.PLAIN-menu.MIXED)*menu.TICK
            assert plain.denominator == 1
            residues.add((int(plain)-discount) % step)
    assert len(residues) == 12  # Ties after rounding are exact ties.
    assert int(keys.min())-int(ticks.max()) > -(1 << 63)
    assert int(keys.max())-int(ticks.min()) < (1 << 63)
    return anchor, keys-ticks[groups], residual


def forward(keys, groups, limits, rate=RATE, *, fallback=False):
    """Choose the most expensive as-yet unused ranks at each deadline."""
    anchor, values, residual = prices(keys, groups, rate, fallback)
    available = np.ones(len(keys), dtype=bool)
    counts = np.zeros(20, dtype=np.int64)
    total = 0
    for size, stop in limits:
        eligible = np.flatnonzero(available[:stop])
        selected = eligible[np.argpartition(values[eligible], -size)[-size:]]
        available[selected] = False
        counts += np.bincount(groups[selected], minlength=20)
        total += menu.blocks.sum_keys(values[selected])
    jobs = sum(size for size, _ in limits)
    assert int(counts.sum()) == jobs == len(keys)-int(available.sum())
    correction = sum(int(counts[g])*value for g, value in residual.items())
    assert 0 <= correction < F(jobs, menu.TICK)
    amount = anchor*jobs + F(total, menu.TICK) - correction
    mixed = sum(int(counts[g])*(316+g//10-2*(g%10)) for g in residual)
    return amount, mixed, (int(counts[9]), int(counts[19]))


def replay(plan, density, rank, keys, groups, rounded):
    """Compare forward exact prices to the archived reverse sum and decimal bill."""
    limits = coverage.deadlines(plan.jobs, rank)
    amount, mixed, selected = forward(keys, groups, limits)
    sums = coverage.ceilings(rounded, limits)
    raw = menu.unit(298, 1, RATE)*plan.jobs + F(sums[1], menu.TICK)
    assert 0 <= raw-amount < F(plan.jobs, menu.TICK)
    pilot = (amount+menu.charge(plan, TARIFF))/menu.YEAR
    full = (amount+menu.charge(plan, TARIFF, distinct=True))/menu.YEAR
    assert full > pilot

    # Decimal reverse sum at the previous setup rate, with the full extra
    # charge for initial plans and retries restored separately.
    rate = D(RATE.numerator)/RATE.denominator
    previous, reverse = coverage.budget(density, plan.jobs, plan.grants, plan.windows, sums, rate)
    setup = (D("204.122262")-coverage.SETUP)*(plan.jobs+D("1.05")*plan.grants)/coverage.YEAR_MS
    repeated = F(previous+setup)
    assert abs(F(reverse+setup)-(raw-amount)/menu.YEAR-full) < F(1, 10**42)
    assert min(repeated, full) > pilot
    print("Yield, bits, tests, old pilot, distinct pilot, integration, released reserve",
          density, round(menu.grid.BITS(plan.windows), 6), plan.jobs,
          *(menu.bounds.audit.show(x) for x in (repeated, pilot, full, max(repeated, full)-full)))
    if plan.windows == WINDOWS:
        assert repeated > full
        print("Exact mixed spans, d=512 counts by span total", mixed, selected)
        if density == 1:
            assert round(repeated, 12) == F("93537.531108516572")
            fallback, _, chosen = forward(keys, groups, limits, fallback=True)
            difference = (fallback-amount)/menu.YEAR
            counts = np.bincount(groups[:rank], minlength=20)
            upper = (298*int(counts[9])+299*int(counts[19]))*menu.M*(menu.STAGED-RATE)/menu.YEAR
            assert 0 <= difference <= upper
            print("Revert d=512 only, maximizing counts, extra cost, upper limit, revised bill",
                  chosen, *(menu.bounds.audit.show(x) for x in (difference, upper, full+difference)))
    return full, repeated


def main():
    low, high = capacity_bounds()
    print("Independent price range", *(menu.bounds.audit.show(x) for x in (low, high)))
    plans, target = menu.grid.plans()
    assert len(plans) == 14
    with redirect_stdout(None):
        data = menu.prefix.inventory()
    columns, rows, cells, keys = data
    groups = coverage.classes(columns, rows, cells, keys)
    counts = np.bincount(groups, minlength=20)
    for b, expected in CAPACITIES.items():
        assert tuple(counts[s+10*(b-316)] for s in menu.SHIFTS) == expected
    rate = D(RATE.numerator)/RATE.denominator
    rounded = coverage.adjust(keys, groups, rate, menu.blocks.K_RATES[1])
    assert np.array_equal(rounded, prices(keys, groups, RATE)[1])
    costs = []
    for density, expected in PLANS.items():
        jobs, grants, score = menu.grid.quota(WINDOWS, target, density)
        assert (jobs, grants, round(score, 15)) == (expected.jobs, expected.grants, expected.score)
        limits = coverage.deadlines(jobs, expected.rank)
        assert coverage.ceilings(keys, limits) == (expected.repeated, expected.distinct)
        if density == 1:
            prior, mixed, _ = forward(keys, groups, limits, menu.STAGED)
            assert mixed == 491_100_024
            nominal, = (row for row in plans if row.windows == WINDOWS)
            assert nominal.jobs == jobs and nominal.grants == grants
            older = (prior+menu.charge(nominal, menu.TARIFF, distinct=True))/menu.YEAR
            assert older == menu.bounds.history(density)[0][1]
            cases = plans
        else:
            cases = [menu.grid.depth.Plan("stress", WINDOWS, jobs, grants, score, D(0), D(0))]
        for plan in cases:
            assert plan.score >= target
            full, previous = replay(plan, density, expected.rank, keys, groups, rounded)
            if density == 1:
                costs.append((full, plan.windows, previous))
    (cost, windows, prior), (second, alternate, _) = sorted(costs)[:2]
    assert low <= cost <= high and windows == WINDOWS
    print("Winning depth and gap to runner-up", round(menu.grid.BITS(windows), 6),
          round(menu.grid.BITS(alternate), 6), menu.bounds.audit.show(second-cost))
    print("Reservation decrease %, ratio", menu.bounds.audit.show(100*(1-cost/prior)),
          menu.bounds.audit.show(prior/cost))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    with localcontext() as context, ctx.workprec(224):
        context.prec = 60
        main()
