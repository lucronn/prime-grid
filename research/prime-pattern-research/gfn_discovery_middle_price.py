"""Joint middle and cooperative boundary price thresholds for the GFN search."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

from gfn_discovery_direct_native import REFERENCE, audit as audit_reference
from gfn_discovery_direct_paths import (
    arrangements, dot, fixed_paths, metrics, planes_for_reference, retimed, seam,
)
from gfn_discovery_dot import TRAFFIC, price, protected_campaigns
from gfn_discovery_middle_native import HIGH, LOW, ROWS, audit, encoded_middle, profile
from gfn_skip_counts import MIDDLE, instructions
from gfn_skip_root_stalls import controls

AXES = ("visits", "spacing", "waits")
RELATIVE = (F(1, 2), F(1), F(2))


def reference_middle(folder):
    text = (folder/"assembly.txt").read_text()
    kernels = instructions(text, False, kernel_count=text.count("Function : "))
    timing = controls(folder, kernels)
    name, = [symbol for symbol in kernels if "oct_detail6middle" in symbol]
    return profile(kernels[name], timing[name])[:3]


def receipts(root, reference):
    with redirect_stdout(None):
        audit_reference(reference, REFERENCE)
        old = [reference_middle(reference/arm) for arm in REFERENCE]
        low = audit(root/"low", "low", LOW+ROWS)
        high = audit(root/"high", "high", HIGH)
    assert old[0] == old[1] == (2582, 4546, 77)
    assert encoded_middle(reference/"v_one") == encoded_middle(reference/"v_four")
    for arm in HIGH:
        assert low[arm] == high[arm]
        assert encoded_middle(root/"low"/arm) == encoded_middle(root/"high"/arm)
    print("Identical middle encodings across both references and each paired arm")
    control = metrics(reference/"v_one")
    assert control == metrics(reference/"v_four")
    # The other six bodies have already matched within each endpoint.
    trials = [metrics(root/point/"original") for point in ("low", "high")]
    return control, trials, old[0], {arm: high[arm][:3] for arm in HIGH}


def scaled(records, a):
    return {name: tuple(int(16*records[a, key][name]) for key in AXES)
            for name in records[a, "visits"]}


def worst_prices(root, reference):
    control, trials, old, arms = receipts(root, reference)
    masks = {tuple(n>0 for n in counts) for counts in arrangements()}
    trace = seam.move(seam.work.make_plan(10, True)[0])
    assert len(masks) == 213 and MIDDLE == 45056
    worst = {}
    mixtures = {relative: set() for relative in RELATIVE}
    for multiplier in (1, 3):
        original = scaled(control, multiplier)
        choices = [scaled(trial, multiplier) for trial in trials]
        rays = planes_for_reference(original)
        assert len(rays) == 12
        for weights in rays:
            charges = {role: dot(row, weights) for role, row in original.items()}
            base = min(fixed_paths(charges, mask) for mask in masks)
            candidate = max(retimed(trace, {role: dot(row, weights) for role, row in table.items()})
                            for table in choices)
            for relative in RELATIVE:
                factor = relative*MIDDLE/(40*16)
                before = F(base, 16)+factor*dot(old, weights)
                ratios = {}
                for arm, costs in arms.items():
                    after = F(candidate, 16)+factor*dot(costs, weights)
                    key = arm, relative
                    ratios[arm] = after/before
                    item = ratios[arm], multiplier, weights
                    worst[key] = max(worst.get(key, item), item)
                start = ratios["fixed_mixed"]
                mixtures[relative].add((start, ratios["row_fixed_mixed"]-start))
    return worst, mixtures, arms


def continuous_choice(arms):
    """Independently solve the three-price envelope for every relative weight."""
    # Use the simultaneous four-case certificate in sixteenths of a unit.
    lower = (3419840, 6932032, 157440)
    upper = (2746784, 5771276, 134363)
    old = (2582, 4546, 77)
    plain, padded = arms["fixed_mixed"], arms["row_fixed_mixed"]

    def difference(row, j):
        # Cross multiply distance minus component j at k = 45056*r/40.
        return (upper[1]*lower[j]-upper[j]*lower[1],
                upper[1]*old[j]+row[1]*lower[j]-upper[j]*old[1]-row[j]*lower[1],
                row[1]*old[j]-row[j]*old[1])

    for row in (plain, padded):
        assert min(difference(row, 0)) > 0
        assert all(row[i]*lower[i] < upper[i]*old[i] for i in range(3))
    assert plain[1] > padded[1] and plain[2] < padded[2]
    p0, p1 = difference(plain, 2), difference(padded, 2)
    assert p0[0] < 0 < min(p0[1:]) and max(p1) < 0
    root = (D(p0[1]**2-4*p0[0]*p0[2]).sqrt()-p0[1])/(2*p0[2])
    print("Distance minus waits polynomials and threshold r", p0, p1, round(root*40/MIDDLE, 17))

    def solve(relative):
        k = relative*MIDDLE/40
        left, right = (a+b*k+c*k*k for a, b, c in (p0, p1))
        fraction = max(F(0), left/(left-right))
        costs = [u+(v-u)*fraction for u, v in zip(plain, padded, strict=True)]
        return max((upper[i]+k*costs[i])/(lower[i]+k*old[i]) for i in range(3)), fraction

    return solve


def alternate(mixtures, solve):
    # For a fixed mix each ratio is linear-fractional in relative cost,
    # with a positive denominator. One endpoint therefore maximizes it.
    panels = dict(mixtures)
    panels["interval"] = mixtures[min(RELATIVE)] | mixtures[max(RELATIVE)]
    schedules = {F(k, n) for n in range(1, 33) for k in range(n+1)}
    for label, lines in panels.items():
        def cost(fraction):
            return max(a+b*fraction for a, b in lines)

        knots = {F(0), F(1)}
        for (a, b), (c, d) in combinations(lines, 2):
            if b != d and 0 < (a-c)/(d-b) < 1:
                knots.add((a-c)/(d-b))
        optimum, fraction = min((cost(x), x) for x in knots)
        assert (optimum, fraction) == solve(min(RELATIVE) if label == "interval" else label)
        rounded, schedule = min((cost(x), x) for x in schedules)
        pure = min(cost(F(0)), cost(F(1)))
        assert optimum <= rounded <= pure
        print("Middle weight, padded fraction, ratio, period-limited fraction, ratio, gain pp",
              label, fraction, optimum, schedule, rounded, round(100*float(pure-optimum), 8))


def thresholds(worst):
    campaigns = list(protected_campaigns())
    thresholds = []
    for density, jobs, starts, score, cap, control, control_gain, inside, _ in campaigns:
        # Replace the earlier arithmetic credit completely. Keep extra grid waits,
        # transfers, setup, protected stops, exits, proofs and retries at the old fee.
        gross = control_gain+TRAFFIC+12*price.BARRIER
        zero = control+inside*gross
        tie = (zero-cap)/inside
        assert abs(zero-inside*tie-cap) < D("1e-45")
        print("Density, jobs, retries, score, years with zero gross cut, tie us, exposure",
              density, jobs, starts, round(score, 13), round(zero, 6), round(tie, 9), round(inside, 9))
        thresholds.append(tie/price.STEP)
    for (arm, relative), (ratio, multiplier, weights) in sorted(worst.items()):
        reduction = 1-D(ratio.numerator)/ratio.denominator
        assert 0 < reduction < 1
        shares = [round(100*t/reduction, 6) for t in thresholds]
        print(arm, relative, ratio, multiplier, weights, round(100*reduction, 7), *shares)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all profile and timing checks")
    cli = ArgumentParser()
    cli.add_argument("root", type=Path)
    cli.add_argument("reference", type=Path)
    args = cli.parse_args()
    with localcontext() as context:
        context.prec = 60
        worst, mixtures, arms = worst_prices(args.root, args.reference)
        thresholds(worst)
        alternate(mixtures, continuous_choice(arms))
