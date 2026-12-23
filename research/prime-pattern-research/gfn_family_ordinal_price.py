"""Check verified three-arm measurements against the current distinct-list bill."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction as F

from flint import ctx
import numpy as np

import gfn_family_intervals as fees
from gfn_family_distinct import RATE, TARIFF, prices, forward
from gfn_family_intervals import coverage, menu, PLANS, WINDOWS, YEAR, TICK

CONTROLS = {D(1): "93490.705158", D(".99"): "94417.313549", D(".95"): "98319.794839"}


def offer(samples):
    passes, ratios, peaks, setups, boundaries = zip(*samples, strict=True)
    assert all(type(ok) is bool for ok in passes)
    observed = [(s, *b) for s, b in zip(setups, boundaries, strict=True)]
    tariff = tuple(map(max, zip(TARIFF, *observed, strict=True)))
    assert all(isinstance(v, F) and v > 0 for v in (*ratios, *peaks, *tariff))
    paired, absolute = RATE*max(ratios), max(peaks)
    rate = max(paired, absolute)
    print("Timing, prior, ratio, absolute, price ms", all(passes),
          *(f"{float(x):.12f}" for x in (RATE, paired, absolute, rate)))
    print("Setup, publication, restore, redraw", *(float(x) for x in tariff))
    return all(passes), rate, tariff


def increments(tariff, reserve):
    def effective(t):
        setup, publication, restore, redraw = t
        return (setup, max(F(fees.EXPORT)+reserve, publication),
                max(fees.RESTORE, restore), max(F(fees.DRAW)+reserve, redraw))
    delta = tuple(x-y for x, y in zip(effective(tariff), effective(TARIFF), strict=True))
    assert min(delta) >= 0
    return delta


def price_bounds(table, plan, rate, tariff, reserve):
    """Bound the change for every feasible list, including the historical pilot gate."""
    setup, pub, restore, draw = increments(tariff, reserve)
    retry = F(21, 20)*plan.grants
    full = 684*pub+683*draw+restore
    fixed = (plan.jobs+retry)*setup+retry*full
    changes = []
    for group, (draws, exports, _, _) in table.items():
        spans = 317+group//10
        mixed = spans-1-2*(group % 10)
        boundaries = 318*full if reserve == 1 else exports*pub+draws*draw+spans*restore
        changes.append(mixed*coverage.M*(rate-RATE)+boundaries)
    return tuple((fixed+plan.jobs*x)/YEAR for x in (min(changes), max(changes)))


def reduced_keys(table, keys, groups, tariff):
    # charge() books 318 full sets of boundaries per primary. Discount only
    # their unused portions, keeping the old check and exit reductions.
    _, pub, restore, draw = increments(tariff, 5)
    discounts = fees.reductions(table, 5)
    for g, (draws, exports, _, _) in table.items():
        delta = (318*684-exports)*pub+(318*683-draws)*draw+(1-g//10)*restore
        assert (delta*TICK).denominator == 1
        discounts[g] += int(delta*TICK)
    assert int(keys.min())-int(discounts.max()) > -(1 << 63)
    return keys-discounts[groups]


def cost(density, plan, limits, reduced, groups, rate, tariff, priced):
    anchor, rounded, _ = priced
    direct, spans, _ = forward(reduced, groups, limits, rate)
    sums = coverage.ceilings(rounded, limits)
    excess = anchor*plan.jobs+F(sums[1], TICK)-direct
    assert 0 <= excess < F(plan.jobs, TICK)
    charge = menu.charge(plan, tariff, distinct=True)
    amount = (charge+direct)/YEAR
    decimal_rate = D(rate.numerator)/rate.denominator
    _, reverse = coverage.budget(density, plan.jobs, plan.grants, plan.windows, sums, decimal_rate)
    correction = charge-menu.charge(plan, menu.TARIFF, distinct=True)
    assert abs(F(reverse)+(correction-excess)/YEAR-amount) < F(1, 10**42)
    return amount, spans


def pilot_ceiling(plan, limits, keys, groups, rate, tariff):
    """The historical hardware gate permitted repetitions at every deadline."""
    anchor, values, _ = prices(keys, groups, rate)
    ticks = sum(int(values[:end].max())*count for count, end in limits)
    return (anchor*plan.jobs+F(ticks, TICK)+menu.charge(plan, tariff))/YEAR


def replay(table, rate, tariff):
    """Reoptimize original, matched-tariff and measured prices at the public deadlines."""
    plans, target = menu.grid.plans()
    assert len(plans) == 14
    keys, groups = fees.inventory()
    scenarios = [(RATE, TARIFF), (RATE, tariff), (rate, tariff)]
    results = {}
    pilots = {}
    for current, charges in dict.fromkeys(scenarios):
        reduced = reduced_keys(table, keys, groups, charges)
        priced = prices(reduced, groups, current)
        step = int(menu.MIXED*TICK)
        assert len({int(priced[1][np.argmax(groups == g)]) % step for g in table}) == 12
        for density, base in PLANS.items():
            n, grants, score = menu.grid.quota(WINDOWS, target, density)
            assert (n, grants, round(score, 15)) == (base.jobs, base.grants, base.score)
            cases = plans if density == 1 else [menu.grid.depth.Plan(
                "stress", WINDOWS, n, grants, score, D(0), D(0))]
            for plan in cases:
                assert plan.score >= target
                limits = coverage.deadlines(plan.jobs, base.rank)
                amount, spans = cost(density, plan, limits, reduced, groups, current, charges, priced)
                results[current, charges, density, plan.windows] = amount
                if plan.windows == WINDOWS:
                    pilots[current, charges, density] = pilot_ceiling(
                        plan, limits, keys, groups, current, charges)
                if plan.windows == WINDOWS and (current, charges) == (RATE, TARIFF):
                    assert round(amount, 6) == F(CONTROLS[density])
                    if density == 1:
                        assert spans == 491_049_068
    passed = True
    for density, base in PLANS.items():
        old, matched, new = [results[r, t, density, WINDOWS] for r, t in scenarios]
        previous, same_fees, proposed = [pilots[r, t, density] for r, t in scenarios]
        # The pilot ceilings round each job up by less than a billing tick.
        error = F(base.jobs, YEAR*TICK)
        if density == 1:
            assert round(previous, 6) == F("93537.531109")
        print("Minimum pilot saving vs both controls, lower bound",
              float(min(previous, same_fees)-proposed-error))
        passed &= proposed+error < min(previous, same_fees)
        lo, hi = price_bounds(table, base, rate, tariff, 5)
        assert lo <= new-old <= hi
        print("Yield, historical, matched, offer, saving %, speedup", density,
              *(f"{float(x):.9f}" for x in (old, matched, new, 100*(1-new/old), old/new)))
        passed &= new < min(old, matched)
    for r, t in dict.fromkeys(scenarios):
        best, second = sorted((results[r, t, D(1), p.windows], p.windows) for p in plans)[:2]
        print("Depth, next depth and gap", round(menu.grid.BITS(best[1]), 6),
              round(menu.grid.BITS(second[1]), 6), float(second[0]-best[0]))
        if (r, t) == (RATE, TARIFF):
            assert best[1] == WINDOWS
    return passed


def evaluate(samples):
    timing, rate, tariff = offer(samples)
    with redirect_stdout(None):
        table = fees.check_counts()
    for density, plan in PLANS.items():
        for reserve in (1, 5):
            lo, hi = price_bounds(table, plan, rate, tariff, reserve)
            print("Yield, reserve, range of extra T4-years", density, reserve,
                  f"{float(lo):.6f}", f"{float(hi):.6f}")
    # With nondecreasing fees a rate at or above RATE cannot improve any list.
    if not timing or rate >= RATE:
        return False
    return replay(table, rate, tariff)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("attempt", nargs="?")
    parser.add_argument("--reverse")
    args = parser.parse_args()
    if not args.attempt:
        assert not args.reverse
        with redirect_stdout(None):
            table = fees.check_counts()
            assert not evaluate([(True, F(1), RATE, TARIFF[0], TARIFF[1:])])
            assert not evaluate([(False, F(".98"), F(5), TARIFF[0], TARIFF[1:])])
            assert not evaluate([(True, F(".98"), RATE, TARIFF[0], TARIFF[1:])])
        assert not replay(table, RATE, TARIFF)
        print("Historical bill, tie, timing and absolute peak checks passed")
        return
    from gfn_family_column_forty_connected import reference
    from gfn_family_ordinal_score import verify
    from gfn_family_ordinal_t4 import configuration

    original = reference()
    reports = [verify(configuration(False), args.attempt, original)]
    if args.reverse:
        assert args.reverse != args.attempt
        reports.append(verify(configuration(True), args.reverse, original))
    for arm in "BR":
        print("Challenger", arm)
        passed = evaluate([record[arm] for record in reports])
        print("Qualification", arm, passed, "independent trials", len(reports))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    with localcontext() as context, ctx.workprec(224):
        context.prec = 60
        main()
