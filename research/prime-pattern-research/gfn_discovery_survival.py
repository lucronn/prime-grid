"""Integrate the weighted sign losses before converting log exposure to discovery odds."""

from contextlib import redirect_stdout
from dataclasses import dataclass, replace
from decimal import Decimal as D, localcontext
from fractions import Fraction
from functools import cache
from itertools import product
from math import prod

from flint import arb, ctx

import gfn_wave_grant_limit as grants
import gfn_wave_late_signs as late
from gfn_discovery_history_price import archive_panel, extra, fifth, final, noise, shared, sign_offer, summed
import gfn_discovery_survival_count as survey
from gfn_discovery_survival_sample import certificate


DUMMY = D(".07")
SURVIVAL = D(".590")
OLD_FEES = (D("112535.807783"), D("113653.136004"))
OFFSETS = ("-.5", "-.25")
# Newton pilot, with the multiplier rounded up. Check all inequalities in Arb.
BALANCED = (
    ("27089.26240306", (".09700291686285895", ".007792094160095356", ".009004921770693146")),
    ("27101.76156663", (".09700234632844024", ".007792078898813623", ".009004900549850715")),
)


def finite_checks():
    """Mix every six-row mask with its complement, including perfectly correlated rows."""
    checks = short = tight = 0
    rate = D(".06")
    half = D(".045")
    deficits = [D(i)/100 for i in (0, 4, 1, 2, 0, 3)]
    widths = [D(i)/1000 for i in (6, 5, 4, 3, 2, 1)]
    for bits in product((0, 1), repeat=6):
        for k in range(1, 7):
            hits = mean = missing = loss = D(0)
            for flag in (0, 1):
                paid = [i for i, bit in enumerate(bits) if bit == flag][:k]
                lifts = [half-deficits[i]+widths[i] for i in paid]
                empty = k-len(paid)
                exposure = sum(lifts)+empty*DUMMY
                actual = 1-prod((1-rate*x.exp() for x in lifts), start=D(1))
                padded = 1-(1-actual)*(1-rate*DUMMY.exp())**empty
                assert padded+D("1e-52") >= 1-(1-rate*(exposure/k).exp())**k
                hits += actual/2
                missing += D(empty)/2
                mean += exposure/2
                loss += sum((deficits[i] for i in paid), D(0))/2
            lower = k*(half+min(widths))-sum(deficits)/2
            assert loss <= sum(deficits)/2 and lower <= mean
            bound = 1-(1-rate*(lower/k).exp())**k-rate*DUMMY.exp()*missing
            assert bound <= hits
            short += bool(missing)
            tight += loss == sum(deficits)/2
            checks += 1
    # k=2, p=.6 and exp(S/k)=1 or 1.21. Mean S gives geometric multiplier 1.1.
    def hit(v):
        return 1-(1-Fraction(3, 5)*v)**2

    assert hit(Fraction(11, 10)) > (hit(1)+hit(Fraction(121, 100)))/2
    print("Dependent checks, short, tight loss, failed extrapolation", checks, short, tight, True)


def floor12(x):
    n = (x*10**12).floor().unique_fmpz()
    assert n is not None
    return D(int(n))/10**12


@dataclass(frozen=True)
class MeanExposure:
    prior: late.LateSigns
    survival: D
    intercept: D
    slope: D
    reviews: int

    @cache
    def lower(self, k):
        u = self.survival
        q, r = fifth.Q, self.prior.bands[-1].deficit*late.GRID
        assert fifth.SCALE*noise.MAX_A < q < r and k > u*r
        x = (k-u*r)/(2*self.prior.multiplier)

        def at(a):
            first = u*final.MASS_FLOOR*(q-fifth.SCALE*a)
            second = u*(final.INTERCEPT+final.SLOPE*a)*(r-q)
            third = (k-u*r)*(self.intercept+self.slope*(a+noise.GAP))
            return (first+second+third)/2

        lift = min(at(D(0)), at(noise.MAX_A))
        for band in self.prior.bands:
            inactive = u*band.mass*late.GRID*(band.deficit-late.SWITCH)/2
            lift += min(inactive, x*band.log_floor)
        return lift


def survey_likelihood(points):
    _, _, normalizer = survey.law()
    scale = arb(normalizer.numerator)/normalizer.denominator
    target = 2*(arb(83)/79).log()
    z = survey.HITS
    misses = survey.TRIALS-z
    h = points[0]
    log_count, gradient = summed.count_tangent(points)
    new_gradient = z/h-misses/(scale-h)
    assert 0 < h < scale and 0 < target < scale and new_gradient > 0
    gradient[0] += new_gradient
    log_count += z*(target/h).log()+misses*((scale-target)/(scale-h)).log()
    return log_count, gradient


@cache
def count_plane(index, stage):
    point = summed.POINTS[2+index]
    points = list(map(arb, point.masses))
    m = arb(point.multiplier)
    if stage == "survival":
        count, slopes = summed.count_tangent(points)
    elif stage == "count":
        def candidate(h):
            return survey_likelihood([h]+points[1:])

        low, high = arb(".0969"), arb(".09781")
        assert candidate(low)[1][0] > m > candidate(high)[1][0]
        for _ in range(55):
            mid = (low+high)/2
            if candidate(mid)[1][0] > m:
                low = mid
            else:
                high = mid
        points[0] = high
        count, slopes = candidate(high)
    else:
        assert stage == "balanced"
        multiplier, masses = BALANCED[index]
        m = arb(multiplier)
        points = list(map(arb, masses))
        count, slopes = survey_likelihood(points)
    print("Stage, H point, slope gaps", stage, points[0].str(18), *((m-g).str(7) for g in slopes))
    assert all(0 < m-g < arb("1e-7") for g in slopes)
    return count, sum(g*t for g, t in zip(slopes, points, strict=True))


def tangent(index, offer, cap, u, stage):
    """Balance the derivative at one quota, then certify the global support in Arb."""
    old = final.exposure_sum(cap)+offer.exposure(cap)
    if stage == "balanced":
        offer = replace(offer, multiplier=D(BALANCED[index][0]))
    m = arb(str(offer.multiplier))
    r = offer.bands[-1].deficit*late.GRID
    penalty = u*(fifth.SCALE*final.MASS_FLOOR-final.SLOPE*(r-fifth.Q))
    desired = m*arb(str(penalty/(cap-u*r)))
    v = summed.pair_bound()
    lo, hi = arb(0), arb(1)/256
    assert summed.sign_tangent(lo, v)[1] < desired < summed.sign_tangent(hi, v)[1]
    for _ in range(46):
        a = (lo+hi)/2
        if summed.sign_tangent(a, v)[1] < desired:
            lo = a
        else:
            hi = a
    a = (lo+hi)/2
    sign, derivative = summed.sign_tangent(a, v)
    count, adjustment = count_plane(index, stage)
    residual = count+sign-arb(summed.THRESHOLD).log()
    if stage == "balanced":
        assert abs(residual) < arb("1e-8")
        x = (cap-u*r)/(2*offer.multiplier)
        for band in offer.bands:
            assert u*band.mass*late.GRID*(band.deficit-late.SWITCH)/2 < x*band.log_floor
        print("Likelihood contact residual", residual.str(9))
    constant = residual+adjustment-derivative*a
    intercept, slope = floor12(constant/m), floor12(derivative/m)
    assert abs((cap-u*r)*slope-penalty) < D(".00001")
    reviews = {"survival": 1, "count": 2, "balanced": 3}
    model = MeanExposure(offer, u, intercept, slope, reviews[stage])
    print("u, sign point, intercept, slope, cap lift over old", u, a.str(16),
          intercept, slope, round(model.lower(cap)-old, 12))
    return model


def score(cap, rates, density, offset, counts, widths, *, band):
    targets, deficit, missing = shared.allocation(cap, rates, offset, counts, widths)
    p = final.campaign.budget.models.prime_rate(density)
    assert p*D(".13").exp()*cap < 1
    upper = sum(map(D, (".101087296434", ".008053088075", ".00932001100056")))
    assert upper/2+widths[0]/final.HEIGHT < DUMMY
    assert upper+widths[0]/final.HEIGHT < D(".13")
    costs, rows = final.checkpoints(cap)
    assert len(rows) == 13 and all(w >= 0 for _, w, _ in rows)
    value = -shared.fixed_debit()-band.prior.sample_risk-band.reviews*fifth.REVIEW
    for k, weight, _ in rows:
        total = (final.width(k, targets, widths)-deficit)/final.HEIGHT+band.lower(k)
        assert 0 < total < k*DUMMY
        hit = 1-(1-p*(total/k).exp())**k
        value += weight*(hit-p*DUMMY.exp()*missing)
    return value, targets, costs, deficit, missing


def bounded(plan, slow, serial):
    """Recheck the grant charge and both alarm margins for this exact quota."""
    case = grants.price.Plan("wider", plan.jobs, plan.high, plan.retries, slow,
                             str(plan.score), str(serial))

    def bill(used):
        priced = replace(plan, retries=used)
        return fifth.exact.years(fifth.exact.envelopes(priced, min(slow, used)), fifth.exact.REFERENCE)

    with redirect_stdout(None):
        full = bill(plan.retries)
        fast = (full-bill(plan.retries-1))*grants.YEAR
        assert fast >= Fraction(grants.FLOOR) > Fraction(grants.DROP)
        for used in (0, slow-1, slow, slow+1, plan.retries//2):
            assert (full-bill(used))*grants.YEAR >= fast*(plan.retries-used)
        margins = grants.price.risk((case,))
        years = grants.audit(case, serial, margins)
    print("Least headroom for each alarm", *(min(row[2], key=float).str(10) for row in margins))
    return years


def study(index, panel):
    bill, groups, inputs, screen, adverse, band = panel
    with redirect_stdout(None):
        offer = sign_offer(index, band)
    prior = grants.price.PLANS[2+index]
    control, slow = fifth.plan_at(extra.OLD[index], bill, groups, inputs, prior.jobs, OFFSETS[index], offer)
    assert (control.high, control.retries, slow) == (prior.blocks, prior.retries, prior.slow)
    assert round(control.score, 18) == D(prior.score)
    serial = fifth.price(control, slow, screen, 4)
    assert round(serial, 9) == D(prior.years)
    old = bounded(control, slow, serial)
    assert round(old, 6) == OLD_FEES[index]
    print("Prior density, jobs, score, unsplit and bounded", control.density, control.jobs,
          round(control.score, 18), round(serial, 9), round(old, 9))
    counts, widths, rates = inputs
    designs = (("survival", D(1)), ("survival", SURVIVAL), ("count", D(1)),
               ("count", SURVIVAL), ("balanced", SURVIVAL))
    for stage, u in designs:
        model = tangent(index, offer, control.jobs, u, stage)
        if stage == "survival" and u == 1:
            value = score(control.jobs, rates, control.density, D(OFFSETS[index]), counts,
                          widths, band=model)[0]
            print("Unit survival score at prior cap and offset", round(value, 18))
            continue
        change = model.lower(control.jobs)-final.exposure_sum(control.jobs)-offer.exposure(control.jobs)
        ref = shared.Reference(control.density, control.score, control.jobs-round(change), control.retries,
                               control.width, control.high, old)
        chosen, below, best, tick = shared.crossing(
            ref, rates, control, groups, counts, widths, radius=16, band=model, scorer=score)
        plan, offset, _, missing, slow, _ = chosen
        assert below < control.score <= plan.score <= best
        ordinary = fifth.price(plan, slow, screen, 4+model.reviews)
        revised = bounded(plan, slow, ordinary)
        print("Clears both ten-year gates", old-revised > 10 and serial-ordinary > 10)
        print("Cap, saved jobs, selected and best offsets, width, high, retries, slow, shortage",
              plan.jobs, control.jobs-plan.jobs, offset, tick, plan.width, plan.high,
              plan.retries, slow, round(missing, 12))
        print("Neighbor, selected and best", *(round(v, 18) for v in (below, plan.score, best)))
        print("Unsplit, saved, bounded, saved, %, speedup", *(round(v, 12) for v in (
            ordinary, serial-ordinary, revised, old-revised, 100*(1-revised/old), old/revised)))
        print("Common adverse tariff, old, revised, saved",
              *(round(v, 9) for v in (old+adverse-screen, revised+adverse-screen, old-revised)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all survival, recovery and billing checks")
    with ctx.workprec(256), localcontext() as decimal:
        decimal.prec = 60
        finite_checks()
        fifth.finite_controls()
        certificate(8525)
        with redirect_stdout(None):
            panel = archive_panel()
        for scenario in range(2):
            study(scenario, panel)
