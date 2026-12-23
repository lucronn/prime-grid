"""Reprice ideal GFN screening and bound the old cyclic forecast across all depths."""

from contextlib import redirect_stdout
from dataclasses import replace
from decimal import Decimal as D, localcontext

from flint import arb, ctx

import gfn_joint_exposure as joint
from gfn_joint_exposure import campaign, cyclic, mass
from gfn_progression_budget import RECOVERY, discounts
from gfn_quarter_grh import kernel


QUARTER = D(".25")
RETRY_ALLOWANCE = D(".00037423")
CROSSINGS = {
    # Sign-only change at the old count bound, then ideal 83, quarter and 84.
    D(1): (D(".000036740"), 1_570_046, 1_574_498, 1_568_428, 1_555_794),
    D(".99"): (D(".000036027"), 1_585_982, 1_590_480, 1_584_348, 1_571_585),
}


def years(case):
    return case.price(cyclic.MIXED, cyclic.PLAIN).total


def removal_floor(value):
    ticks = (value*10**12).floor().unique_fmpz()
    return D(int(ticks))/10**12


def grh_limits():
    """Bound the outward ramps for the nonnegative character average, conditional on GRH."""
    modulus = 1 << 24
    start = arb(2)**79
    h = arb(36)/100_000
    left = start*(-h).exp()
    coefficient = kernel(h, modulus)
    for bits, bound in ((79, ".000113"), (83, ".000072")):
        right = arb(2)**bits
        ramps = h*(1/left.log()+1/right.log())/2
        zeros = sum(modulus*coefficient/(t.sqrt()*t.log())+
                    modulus/(t*t.log()*(1-t**-2)) for t in (left, right))
        # The conversion from A/q to A/(q-1) costs at most X/(X-1).
        main = (arb(86)/79).log()
        excess = ramps+zeros+(main+ramps+zeros)/(start-1)
        assert excess < arb(bound)
        print("GRH only, lower depth and excess", bits, excess.str(16), "<", bound)


def chords(case, extra, inputs):
    """Minorize the old price by secants through costs net of one rounded retry."""
    assert cyclic.MIXED > cyclic.PLAIN
    retry = (case.bill.retry+campaign.PREMIUM*campaign.carry.SPAN*cyclic.MIXED/1000)/campaign.YEAR
    assert 0 < retry < RETRY_ALLOWANCE
    widths, suffixes, valuations = inputs[:3]
    knots = [1_300_000, 1_680_000]
    knots += [c for c in suffixes+valuations if 1_300_000 < c < 1_680_000]
    knots.sort()
    assert knots == [1_300_000, 1_376_902, 1_531_651, 1_640_989, 1_680_000]
    rows = []
    for jobs in knots:
        width, low = discounts(jobs, widths, suffixes, valuations)
        retries = RECOVERY.capacities(jobs, RECOVERY.PAIRED)[0]+5000
        tariff = replace(case, jobs=jobs, width=width, low=low, retries=retries)
        rows.append((jobs, years(tariff)+extra-RETRY_ALLOWANCE))
    for (start, base), (end, top) in zip(rows, rows[1:]):
        slope = (top-base)/(end-start)
        assert slope > 0
        yield start, arb(str(base)), arb(str(slope))


def ceiling(n, original, limits, lines, screen, low, high, error, power=1):
    """Use a tangent to each convex relaxed price at an approximate stationary point."""
    lower, upper = arb(2)**(low-83)-1, arb(2)**(high-83)-1
    log2 = arb(2).log()
    scale = arb(n)*(-arb(error)-arb("2e-17")).exp()/(1+arb(str(limits)))
    assert scale*(arb(79)/high)**power > 1_300_000 and scale < 1_680_000
    charge = arb(str(screen))
    bounds = []
    for start, base, slope in lines:
        # Bisection selects the tangent point only. Both endpoints certify its bound.
        left, right = lower, upper
        for _ in range(55):
            x = (left+right)/2
            bits = 83+(1+x).log()/log2
            jobs = scale*(79/bits)**power
            derivative = charge-slope*power*jobs/(bits*log2*(1+x))
            if derivative < 0:
                left = x
            else:
                right = x
        cost = base+slope*(jobs-start)+charge*(x-arb(1)/4)
        for edge in (lower, upper):
            saving = arb(str(original))-cost-derivative*(edge-x)
            ticks = (saving*10**6).ceil().unique_fmpz()
            bounds.append((int(ticks), float(x)))
    ticks, fraction = max(bounds)
    print("Depth interval, error, power, tangent x, saving ceiling",
          low, high, error, power, round(fraction, 9), D(ticks)/10**6)


def study(case, extra, inputs, fees, screen, sign_only):
    n = case.intended
    original = years(case)+extra
    limit, sign_cap, at83, quarter, at84 = CROSSINGS[case.density]
    with redirect_stdout(None):
        base = campaign.prior.phase.build(4, case.density, fees)
        _, _, _, lost, _, fill, gross = campaign.budget.cycle(
            n, case.density, inputs[0], base.old_price, campaign.PLAN)
    debit = mass.DEBIT+joint.DEBIT
    available = gross-RECOVERY.RESIDUAL-campaign.budget.TAIL-D("1e-19")-campaign.pool.DEBIT-debit
    assert 0 < available-case.score < limit
    assert n <= campaign.PLAN.alpha*campaign.PLAN.counts[-1]
    print("Density, intended, expected shortage bound, target, original years, omission room",
          case.density, n, round(lost, 6), round(case.score, 15), round(original, 9),
          round(available-case.score, 12))

    def quote(label, cap, rate, fraction):
        def plan(jobs):
            return cyclic.capped_plan(case, inputs, n, rate, jobs, fill, gross, debit)[0]

        previous, revised = plan(cap-1), plan(cap)
        assert previous.score < case.score <= revised.score
        cost = years(revised)+extra+screen*(fraction-QUARTER)
        print(label, "removal, cap, scores, cost, saved, %, speedup", rate, cap,
              round(previous.score, 15), round(revised.score, 15),
              *(round(t, 9) for t in (cost, original-cost, 100*(1-cost/original), original/cost)))
        if label == "Ideal quarter":
            print("Score at original cap", round(plan(case.jobs).score, 15))
        return cost

    bits = 83+(arb(5)/4).log()/arb(2).log()
    quote("Sign only", sign_cap, sign_only, QUARTER)
    first = quote("Ideal 83", at83, removal_floor(arb(4)/83), D(0))
    second = quote("Ideal quarter", quarter, removal_floor(1-79/bits), QUARTER)
    third = quote("Ideal 84", at84, removal_floor(arb(5)/84), D(1))
    print("Quarter surcharge to tie 83, remaining tariff discount to tie quarter %",
          round(100*(first-second)/(screen*QUARTER), 6),
          round(100*(third-second)/(screen*(1-QUARTER)), 6))
    lines = list(chords(case, extra, inputs))
    args = n, original, limit, lines, screen
    ceiling(*args, 79, 86, "0")
    ceiling(*args, 79, 83, ".000113")
    ceiling(*args, 83, 86, ".000072")
    ceiling(*args, 79, 86, "0", power=2)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable model checks")
    with localcontext() as context, ctx.workprec(192):
        context.prec = 60
        assert arb(1)/(2*(cyclic.START-1)) < arb("2e-17")
        with redirect_stdout(None):
            plans = joint.study()
            inputs = cyclic.schedule_inputs()
            count_floor = mass.mass_bound(inputs[3])[1]
            fees = campaign.carry.prices()
        sign_only = removal_floor(1-(-arb(str(count_floor))/2).exp())
        screen = campaign.paired.WORST*D("1.25")*(1 << 59)/campaign.YEAR
        print("Old count floor, full 84th band T4-years", count_floor, round(screen, 12))
        grh_limits()
        for case, extra in plans:
            study(case, extra, inputs, fees, screen, sign_only)
