"""Carry-path cuts needed to beat the current matched five-factor campaign."""

from decimal import Decimal as D, ROUND_CEILING, localcontext

import gfn_aligned_octet_seam as seam
import gfn_aligned_octet_tile_price as price
from gfn_aligned_octet_dispatch import arrangements, fixed_paths
from gfn_discovery_direct_gain import HIGH, LOW


CONTROL = dict(entry=350, I=861, H=853, F=887, C=849, B=D("887.375"),
               idleI=21, idle0=14, idleC=17)
FIXED = dict(entry=357, I=860, H=852, F=886, idleI=20, idle0=13, idleC=16)
PAIRING = (4, 0, 0, 0, 10, 22, 4, 0, 0)
TRAFFIC = D("115.020900")
ARMS = ((D(1), 1_600_003, D(".50008836246"), D("112524.879600")),
        (D(".99"), 1_616_167, D(".50008867697"), D("113642.206628")))


def fixed():
    # A maximum depends only on which role combinations occur.
    vectors = list(arrangements())
    masks = {tuple(n > 0 for n in row) for row in vectors}
    assert len(vectors) == 20952 and PAIRING in vectors
    assert all(any(row[k] for k in (0, 1, 3)) for row in masks)
    reference = {row: fixed_paths(CONTROL, row) for row in masks}
    assert min(reference.values()) == price.REFERENCE["minimum"]
    assert max(reference.values()) == price.REFERENCE["maximum"]
    print("Fixed vectors and distinct masks", len(vectors), len(masks))
    free = {row: fixed_paths(dict(FIXED, C=0, B=0), row) for row in masks}
    paired = max(reference[row]-free[row] for row in masks)*price.HALF_WEIGHT
    upper = (max(reference.values())-min(free.values()))*price.HALF_WEIGHT
    print("Free carry best versus V on same and independently chosen placements, us",
          round(paired, 6), round(upper, 6))
    for a in (3, 1):
        c, b = (696, D("734.4375")) if a == 3 else (694, D("732.375"))
        aligned = dict(FIXED, C=c, B=b)
        cut = dict(FIXED, C=c-80, B=b-80)
        before = {row: fixed_paths(aligned, row) for row in masks}
        after = {row: fixed_paths(cut, row) for row in masks}
        assert min(before.values()) == fixed_paths(aligned, PAIRING)
        assert min(after.values()) == fixed_paths(cut, PAIRING)
        assert min(before.values())-min(after.values()) == 160
        full = max(before[row]-free[row] for row in masks)
        print("Fixed multiplier, min before/after, upper saving us for 80 and free",
              a, min(before.values()), min(after.values()),
              round(max(before[row]-after[row] for row in masks)*price.HALF_WEIGHT, 6),
              round(full*price.HALF_WEIGHT, 6))
    return paired, upper


def retimed(plan, weights):
    """Rebuild the peak from the most expensive occupied lower half in each group."""
    idle = weights["idleC"]
    load = 2*weights["entry"]
    count = 0
    for inverse, carry, forward in plan:
        if not (inverse or carry or forward):
            continue
        columns = [weights["F"]]*len(forward)+[weights["I"]]*len(inverse)
        columns.extend([weights["idleI"]]*(40-len(columns)))
        upper = idle
        if carry:
            upper = weights["C" if count else "B"]
            count += 1
        load += max(max(columns[:8])+idle, max(columns[8:])+upper)
    assert count == 128
    return load


def loads(plan, cut):
    result = []
    for a in (3, 1):
        weights = price.paths(a)
        original, epochs = seam.score(plan, a)
        assert epochs == 142 and original == retimed(plan, weights)
        weights["C"] -= cut
        weights["B"] -= cut
        reduced = retimed(plan, weights)
        assert reduced == original-128*cut
        result.append(reduced)
    return result


def trial_gains(plan, profiles):
    gains = []
    for a in (3, 1):
        weights = dict(profiles[a])
        weights["B"] = D(str(weights["B"]))
        load = retimed(plan, weights)
        gain = (price.REFERENCE["minimum"]-load)*price.HALF_WEIGHT-12*price.BARRIER-TRAFFIC
        print("Trial multiplier, load and internal gain us", a, load, round(gain, 9))
        gains.append(gain)
    return gains


def campaign(profiles):
    paired, upper = fixed()
    plan = seam.move(seam.work.make_plan(10, True)[0])
    base = loads(plan, 0)
    assert base == [D("208917.4375"), D("208661.375")]
    assert loads(plan, 80) == [v-10240 for v in base]
    gains = [(price.REFERENCE["minimum"]-v)*price.HALF_WEIGHT-12*price.BARRIER-TRAFFIC
             for v in base]
    trial = trial_gains(plan, profiles) if profiles is not None else None
    windows = int((D(2)**(price.DEPTH-44)).to_integral_value(rounding=ROUND_CEILING))
    bits = 44+D(windows).ln()/D(2).ln()
    late = (windows-(1 << 26))*price.FEE/price.YEAR
    moment = price.fourth_ceiling(price.LIVE)
    mixed, overhead, retry, fixed_fee = price.proof_cost(LOW, HIGH, D("18.919517"))
    for density, jobs, target, budget in ARMS:
        probability = price.PROBABILITY*density*bits
        score, starts, _ = price.supply_score(jobs, probability, moment)
        prior = price.supply_score(jobs-1, probability, moment)[0]
        assert prior < target <= score-D("6e-37")
        rest = (fixed_fee+jobs*overhead+starts*retry+3*86400)/price.YEAR+price.EARLY
        extra = D("1.05")*starts
        nm = jobs*mixed
        np = jobs*price.PLAIN+extra*price.carry.SPAN
        bridge = (318*jobs+extra)*1367/(1000*price.YEAR)
        per_us = (D(nm)*32/33+np*31/32)/(10**6*price.YEAR)
        per_cut = per_us*128*price.HALF_WEIGHT
        print("Density, jobs, starts, adjacent scores", density, jobs, starts,
              round(prior, 13), round(score, 13))
        print("Years per bridge ms each, internal us, cut", *(round(v, 9) for v in
              (bridge, per_us, per_cut)))
        for fee in (D(".62"), D(1)):
            def cost(rates):
                m, p = rates
                assert 0 < m < p
                return rest+fee*late+(nm*m+np*p)/(1000*price.YEAR)

            control = cost(price.V_RATES[1:])
            # Favor fixed pairing with free carries, no new endpoints and zero traffic.
            optimistic = control-upper*per_us
            assert optimistic > budget
            print("Late factor, V, fixed floors same and independent placements",
                  fee, round(control, 6), round(control-paired*per_us, 6), round(optimistic, 6))
            for credit in (0, 5):
                uncut = cost(price.new_rates(gains, credit))
                needed = (uncut-budget)/per_cut
                gate = int(needed)+1
                assert 1 <= gate <= 100
                def predict(cut):
                    reduced = [gain+128*cut*price.HALF_WEIGHT for gain in gains]
                    forecast = cost(price.new_rates(reduced, credit))
                    assert abs(forecast-(uncut-cut*per_cut)) < D("1e-45")
                    return forecast

                assert predict(gate) < budget <= predict(gate-1)
                forecast = predict(80)
                margin = budget-forecast
                print("Middle, uncut, threshold, minimum, 80 years, saved %, speedup,"
                      " equal bridge ms", credit, round(uncut, 6), round(needed, 6), gate,
                      round(forecast, 6), round(100*margin/budget, 7), round(budget/forecast, 8),
                      round(margin/bridge, 6))
                if trial is not None:
                    years = cost(price.new_rates(trial, credit))
                    slack = budget-years
                    print("Trial middle, years, saved %, speedup, equal bridge ms, internal us",
                          credit, round(years, 6), round(100*slack/budget, 7),
                          round(budget/years, 8), round(slack/bridge, 6), round(slack/per_us, 6))


def study(profiles=None):
    """Optionally supply retimed loop_profiles keyed by multiplier, 3 and 1."""
    with localcontext() as context:
        context.prec = 60
        campaign(profiles)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    study()
