"""Joint GFN mass and sign confidence at the two archived screen cutoffs."""

from contextlib import redirect_stdout
from dataclasses import dataclass, replace
from decimal import Decimal as D, ROUND_CEILING, localcontext
from fractions import Fraction as F
from itertools import product
from math import comb
from sys import argv

from flint import arb, ctx

import gfn_joint_exposure as joint
import gfn_skip_slope_price as exact
import gfn_wave_dispatch as dispatch
import gfn_wave_extend as extra
import gfn_wave_final as final
import gfn_wave_shared as shared


REVIEW = D("1e-8")
WIDE_CAPS = (1_563_008, 1_578_803)
PILOT_CAPS = (1_562_823, 1_578_615)
CONTROL = (D("112688.772868"), D("113807.316182"))
SCALE = 7_200_000
Q = final.QUARTER_LOSS


def finite_controls():
    """Adaptive second law, including degenerate counts and a charge for either crossing."""
    def binomial(n, p, z):
        return comb(n, z)*p**z*(1-p)**(n-z)

    cases = crossings = 0
    for first, choice in product((F(1, 4), F(2, 3)), range(1, 7)):
        paths = []
        for z in range(5):
            old = binomial(4, first, z)
            w = binomial(4, F(3, 5), z)/old
            p = F(z, 4)
            alt = F(choice, 8)
            expected = F()
            for t in range(4):
                probability = binomial(3, p, t)
                if not probability:
                    continue
                ratio = binomial(3, alt, t)/probability
                expected += probability*ratio
                paths.append((old*probability, w, w*ratio))
                cases += 1
            assert expected <= 1
        assert sum(p*w for p, w, _ in paths) == 1
        for threshold in {max(w, v) for _, w, v in paths}:
            tail = sum(p for p, w, v in paths if max(w, v) >= threshold)
            assert tail*threshold <= 1
            crossings += 1
    assert (7*2*100*6+2*99)*joint.RISK < joint.DEBIT
    identities = 0
    for h, j, k, count in product(range(1, 6), range(4), range(4), range(13)):
        p, q, r = 2, 4, 7
        actual = h*max(0, count-p)+j*max(0, count-q)+k*max(0, count-r)
        old = h*(q-p)+(h+j)*(count-q)
        new = old+k*max(0, count-r)
        assert new <= actual
        if count >= r:
            assert new == h*(q-p)+(h+j)*(r-q)+(h+j+k)*(count-r)
        identities += 1
    print("Adaptive paths, crossing thresholds, exposure identities", cases, crossings, identities)


def streams():
    paired, gram, marks = joint.campaign.paired, joint.campaign.gram, joint.campaign.pool.marks
    bands, factor = gram.strata(False)
    sample = extra.sample
    early = ((marks.PROPOSALS, marks.OBSERVED[83][0], F(4)),
             (paired.TRIALS, paired.OBSERVED[83].accepted, F(4*paired.BLOCKS*paired.TOTIENT, paired.START)),
             (gram.DRAWS, gram.OBSERVED[83][0], F(len(bands)*gram.ALLOWED, factor)))
    _, quarter = joint.mass.streams()
    scale = F((extra.LENGTH//sample.PERIOD)*sample.ALLOWED, extra.START)
    fifth = (sample.TRIALS, extra.OBSERVED[0], scale)
    assert [z for _, z, _ in (*early, quarter, fifth)] == [25898, 33424, 71719, 45453, 43811]
    return early, (quarter,), (fifth,)


def group_bound(rows, target, multiplier):
    """Find a safe tangent by rational bisection and certify each derivative in Arb."""
    low, high = F(0), min(F(z, n)*scale for n, z, scale in rows)
    for _ in range(75):
        mid = (low+high)/2
        total = sum(z/mid-(n-z)/(scale-mid) for n, z, scale in rows)
        if total > F(multiplier):
            low = mid
        else:
            high = mid
    point = arb(high.numerator)/high.denominator
    gradient = intercept = arb(0)
    for n, z, scale in rows:
        f = arb(scale.numerator)/scale.denominator
        g = z/point-(n-z)/(f-point)
        assert 0 < target < f and 0 < point < f and g > 0
        gradient += g
        intercept += z*(target/point).log()+(n-z)*((f-target)/(f-point)).log()+g*point
    assert gradient < arb(str(multiplier))
    return intercept


def downward(ball):
    scale = 10**16
    integer = (ball*scale).floor().unique_fmpz()
    assert integer is not None
    return D(int(integer))/scale


def witness(stake):
    """Use the same disjoint pairs and shortfall observations for a protected stake."""
    gram = joint.campaign.gram
    m, deficit, _, squares = gram.OBSERVED[83]
    assert stake in (15, 16) and gram.ROWS == 65_536
    lam = arb(stake)/100
    gamma = m*lam/gram.ROWS
    assert gamma < arb("1.95")
    pairs = gram.ROWS//2
    q = arb(squares)/(m*m*pairs)
    eta = arb(".98")
    moment = (q.sqrt()+((-((1-eta).log())-eta)*q-arb(str(joint.RISK)).log()/pairs)/eta)/4
    phi = -4*((1-lam/2).log()+lam/2)
    return -((1-gamma/2).log())*deficit/m+m*phi*moment, m*lam


def tangent(multiplier, wide, stake):
    charge, coefficient = witness(stake)
    end = 83+(arb(5)/4).log()/arb(2).log()
    deeper = 83+(arb(13)/8).log()/arb(2).log()
    targets = (2*(arb(83)/79).log(), 2*(end/83).log(), 2*(deeper/end).log())
    rows = streams()
    constant = arb(str(joint.RISK)).log()-charge
    for group, target in zip(rows[:2+wide], targets[:2+wide], strict=True):
        constant += group_bound(group, target, multiplier)
    return downward(constant/arb(str(multiplier))), downward(coefficient/arb(str(multiplier)))


@dataclass(frozen=True)
class Continuation:
    intercept: D
    slope: D
    boundary: D
    fallback: D
    sample_risk: D

    @property
    def mass_floor(self):
        # shared.score checks the maximum slope of the combined padded log lift.
        upper = self.intercept+self.slope*final.MAX_A
        old = final.INTERCEPT+final.SLOPE*final.MAX_A
        return max(self.fallback, upper-old)

    def exposure(self, count):
        prior = final.exposure_sum(count)
        beyond = max(0, D(count)-self.boundary)
        early = final.MASS_FLOOR
        def at(a):
            previous = final.INTERCEPT+final.SLOPE*a
            start = early*(Q-SCALE*a)+previous*(self.boundary-Q)
            return (start+(self.intercept+self.slope*a)*(D(count)-self.boundary))/2

        if count < self.boundary:
            return D(0)
        lower = min(at(D(0)), at(final.MAX_A))
        return max(self.fallback*beyond/2, lower-prior)


def continuation(cap, band, wide, stake):
    boundary = band.twice_deficit if wide else Q
    numerator = D(joint.campaign.gram.OBSERVED[83][0])*stake*(cap-boundary)/100
    denominator = SCALE*final.MASS_FLOOR-final.SLOPE*(boundary-Q)
    multiplier = (numerator/denominator).quantize(D(".001"), rounding=ROUND_CEILING)
    intercept, slope = tangent(multiplier, wide, stake)
    debit = REVIEW+(band.sample_risk if wide else D(0))
    fallback = D(".009027922158") if wide else D(0)
    offer = Continuation(intercept, slope, boundary, fallback, debit)
    assert SCALE*final.MAX_A < Q <= boundary < cap
    assert final.MASS_FLOOR < intercept
    if wide:
        assert intercept > final.INTERCEPT and slope > final.SLOPE
    delta = -SCALE*final.MASS_FLOOR+final.SLOPE*(boundary-Q)+slope*(cap-boundary)
    assert abs(delta) < D(".04")
    print("Continuation, multiplier, intercept, slope, anchor lift",
          wide, multiplier, intercept, slope, round(offer.exposure(cap), 9))
    return offer


def plan_at(ref, bill, groups, inputs, cap, offset, band):
    counts, widths, rates = inputs
    score, targets, (retries, slow), _, _ = shared.score(
        cap, rates, ref.density, D(offset), counts, widths, band=band)
    width = final.width(cap, targets, widths)
    high = extra.valuation.upper_blocks(cap, groups)
    return shared.Campaign(ref.density, cap, cap, retries, score, width, 3*cap, high, bill), slow


def price(plan, slow, extra_cost, review):
    (retries, slow_cap), rows = final.checkpoints(plan.jobs)
    assert (retries, slow_cap) == (plan.retries, slow)
    assert len(rows) == 13 and all(w >= 0 for _, w, _ in rows)
    old = plan.price(*shared.RATES).total+4*final.DAY
    pair = (exact.MIXED, exact.PLAIN)
    with redirect_stdout(None):
        fees = dispatch.verify_fees(plan, pair)
        saved = dispatch.verifier_gain(plan, slow, fees, "inherited", pair)
    rational = exact.years(exact.envelopes(plan, slow), exact.REFERENCE)
    serial = D(rational.numerator)/rational.denominator
    assert abs(old-saved-serial) < D("1e-40")
    return serial+extra_cost+review*final.DAY


def crossed(control, inputs, groups, cap, offer, radius):
    counts, widths, rates = inputs
    ref = shared.Reference(control.density, control.score, cap, control.retries,
                           control.width, control.high, D(0))
    choice, below, best, _ = shared.crossing(ref, rates, control, groups, counts, widths,
                                              radius=radius, band=offer)
    plan, offset, _, missing, slow, _ = choice
    assert below < control.score <= plan.score <= best
    print("Cap, offset, width, blocks, retries, slow, expected shortage", plan.jobs,
          offset, plan.width, plan.high, plan.retries, slow, round(missing, 9))
    print("Previous neighbor, target, selected", *(round(x, 18) for x in (below, control.score, plan.score)))
    return plan, slow


def run(stake):
    finite_controls()
    with redirect_stdout(None):
        band, upper = extra.certificate()
        matched, adverse, batches = extra.tariff()
        counts, widths, rates, revised = extra.panel(upper)
        bill = replace(shared.tariff(4, shared.carry.prices()), screen=shared.SCREEN)
        dispatch.geometry()
        charge, coefficient = joint.gram_witness()
        old_intercept = (joint.tangent()-charge+arb(str(joint.RISK)).log())/arb(joint.MULTIPLIER)
        assert old_intercept > arb(str(final.INTERCEPT))
        assert coefficient/arb(joint.MULTIPLIER) > arb(str(final.SLOPE))
        check_charge, check_coefficient = witness(15)
        assert (check_charge-charge).contains(0) and (check_coefficient-coefficient).contains(0)
        new_i, new_s = tangent(D(joint.MULTIPLIER), True, 15)
    assert new_s >= final.SLOPE and new_i >= final.INTERCEPT+D(".009027922158")
    groups = [final.limits(n) for n in extra.OLD_VAL]
    assert counts[-1] == 3_129_803 and len(counts) == 256 and max(widths) < shared.P
    print("Supply, extra price, adverse price, batches", counts[-1]*revised[-1], matched, adverse, batches)
    print("Original multiplier fifth intercept, slope", new_i, new_s)
    for i, ref in enumerate(extra.OLD):
        print("Density", ref.density)
        base = counts, widths, rates
        larger = counts, widths, revised
        original, slow = plan_at(ref, bill, groups, base, ref.jobs, ("-.5", "-.25")[i], shared.NO_EXTENSION)
        assert (original.width, original.high, original.retries) == (ref.width, ref.blocks, ref.retries)
        prior = price(original, slow, D(0), 0)
        assert round(prior, 6) == D(exact.SERIAL[i].numerator)/exact.SERIAL[i].denominator
        ext, slow = plan_at(ref, bill, groups, larger, WIDE_CAPS[i], ("-.25", "0")[i], band)
        assert ext.score >= original.score
        assert round(ext.price(*shared.RATES).total+4*final.DAY+matched, 6) == CONTROL[i]
        separate = price(ext, slow, matched, 0)
        print("Original control and extended control", round(prior, 9), round(separate, 9))
        smaller = continuation(ref.jobs, band, False, stake)
        shallow, slow = crossed(original, base, groups, ref.jobs-12, smaller, 14)
        first = price(shallow, slow, D(0), 1)
        print("Shallow price and saving", round(first, 9), round(prior-first, 9))
        deeper = continuation(ext.jobs, band, True, stake)
        combined, slow = crossed(ext, larger, groups, PILOT_CAPS[i]-12, deeper, 16)
        total = price(combined, slow, matched, 1)
        print("Deep price, own saving, prior saving, adverse saving, +10% saving",
              *(round(x, 9) for x in (total, separate-total, prior-total,
                                       prior-total+matched-adverse, prior-total-matched/10)))
        for reference, revised_cost in ((prior, first), (separate, total), (prior, total), (first, total)):
            ratio = reference/revised_cost
            print("Percent saved and factor", round(100*(1-1/ratio), 9), round(ratio, 10))
        print("Incremental break-even premium %, seconds per batch",
              round(100*(first-total)/matched, 9), round((first-total)*shared.YEAR/batches, 9))
        print("Half-year and ten-year gates", prior-first >= D(".5"), separate-total >= 10)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all confidence and price checks")
    with localcontext() as decimal, ctx.workprec(224):
        decimal.prec = 60
        if argv[1:] not in ([], ["--first"]):
            raise SystemExit("The optional --first flag replays the .15 pilot.")
        run(15 if argv[1:] else 16)
