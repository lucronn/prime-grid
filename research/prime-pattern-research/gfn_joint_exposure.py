"""Joint count and sign bounds for the two screened regions on the fixed GFN grid."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction
from itertools import product
from math import comb, prod

from flint import arb, ctx

import gfn_quarter_band as quarter
from gfn_quarter_band import campaign, cyclic, mass


RISK = D("1e-9")
DEBIT = D("1e-5")
MAX_SHORTFALL = D(".002452")
QUARTER_SHORTFALL = D(".002046745514357")
MULTIPLIER = "24500.00001"


def controls():
    """Check conditional normalization and moment domination in small sampling laws."""
    # Different normalizers, including one deliberately shortened support.
    count_laws = []
    for trials, scale, actual, alternative in ((2, 4, 2, 1), (3, 3, 1, 2), (2, 5, 2, 3)):
        p = Fraction(actual, scale)
        u = Fraction(alternative, scale)
        law = []
        for j in range(trials+1):
            probability = comb(trials, j)*p**j*(1-p)**(trials-j)
            ratio = (u/p)**j*((1-u)/(1-p))**(trials-j)
            law.append(probability*ratio)
        count_laws.append(law)
    outcomes = [prod(values) for values in product(*count_laws)]
    assert sum(outcomes) == 1
    print("Finite count outcomes", len(outcomes))

    stake = Fraction(3, 20)
    eta = Fraction(49, 50)
    checks = 0
    for signs in product((-1, 1), repeat=4):
        left, right = signs[:2], signs[2:]
        for p in (Fraction(1, 3), Fraction(3, 5)):
            biases = [p*a+(1-p)*b for a, b in zip(left, right, strict=True)]
            weights = [int(v > 0) for v in biases]
            shortfall = sum(max(v, Fraction(0)) for v in biases)/4
            for m in (1, 2, 3):
                gamma = m*stake/2
                expectation = pair_expectation = Fraction(0)
                for labels in product((0, 1), repeat=m):
                    probability = p**labels.count(0)*(1-p)**labels.count(1)
                    columns = [(left, right)[i] for i in labels]
                    x = [Fraction(sum(a*b for a, b in zip(c, weights, strict=True)), 4)
                         for c in columns]
                    deficits = [Fraction(max(0, sum(row)), 2*m) for row in zip(*columns)]
                    avg = sum(deficits)/2
                    assert sum(x) <= m*avg
                    inner = {(i, j): Fraction(sum(c[i]*c[j] for c in columns), m)
                             for i, j in product(range(2), repeat=2)}
                    positive = sum(max(Fraction(0), v) for v in inner.values())/4
                    assert sum(v*v for v in x) <= m*positive/4
                    column_factor = prod((1-stake*v)/(1-stake*shortfall) for v in x)
                    for pair, value in inner.items():
                        row_factor = prod((1-gamma*deficits[i])/(1-gamma*avg) for i in pair)
                        expectation += probability*column_factor*row_factor/4
                        moment = (1-eta*max(0, value))/(1-eta*positive)
                        pair_expectation += probability*moment/4
                        checks += 1
                assert expectation == pair_expectation == 1
    print("Finite joint sign checks", checks)

    # Verify the two logarithmic bounds over both endpoints and the interior.
    for numerator in range(-100, 101):
        x = arb(numerator)/200
        lam = arb(15)/100
        phi = -4*((1-lam/2).log()+lam/2)
        assert (1-lam*x).log()+lam*x+phi*x*x > -arb("1e-45")
        y = abs(x)
        for m in (1, 2, 3, 4):
            gamma = lam*m/2
            assert (1-gamma*y).log()-2*y*(1-gamma/2).log() > -arb("1e-45")
    print("Log grid checks", 201*5)


def gram_witness():
    """Return the logarithmic charge and the coefficient of the old true shortfall."""
    gram = campaign.gram
    m, deficit, _, square_sum = gram.OBSERVED[83]
    s = gram.ROWS
    count = s//2
    assert s == 2*count
    q = arb(square_sum)/(m*m*count)
    eta = arb(98)/100
    level = -arb(str(RISK)).log()
    moment = (q.sqrt()+(-(1-eta).log()-eta)*q/eta+level/(eta*count))/4
    stake = min(arb(15)/100, arb(195)*s/(100*m))
    gamma = m*stake/s
    assert 0 < gamma < 2 and 0 < stake < 2
    phi = -4*((1-stake/2).log()+stake/2)
    charge = -(1-gamma/2).log()*deficit/m+m*phi*moment
    print("Empirical Q, moment, charge, slope numerator",
          *(v.str(18) for v in (q, moment, charge, m*stake)))
    return charge, m*stake


def tangent():
    """Lower-bound the joint likelihood at the same total-mass coefficient."""
    paired, gram, marks = campaign.paired, campaign.gram, campaign.pool.marks
    bands, factor = gram.strata(False)
    old = [(marks.PROPOSALS, marks.OBSERVED[83][0], arb(4)),
           (paired.TRIALS, paired.OBSERVED[83].accepted,
            arb(4*paired.BLOCKS*paired.TOTIENT)/paired.START),
           (gram.DRAWS, gram.OBSERVED[83][0], arb(len(bands)*gram.ALLOWED)/factor)]
    draws, hits, scale = mass.streams()[1]
    new = [(draws, hits, arb(scale.numerator)/scale.denominator)]
    last = 83+(arb(5)/4).log()/arb(2).log()
    alternatives = (2*(arb(83)/79).log(), 2*(last/83).log())
    points = (arb(".09685387546610"), arb(".00779525677667"))
    intercept = arb(0)
    for streams, target, t in zip((old, new), alternatives, points, strict=True):
        slope = arb(0)
        for count, successes, f in streams:
            failures = count-successes
            assert 0 < t < f and 0 < target < f
            g = successes/t-failures/(f-t)
            assert g > 0
            slope += g
            intercept += successes*(target/t).log()+failures*((f-target)/(f-t)).log()+g*t
        print("Tangent point and summed negative derivative", t.str(17), slope.str(18))
        assert slope < arb(MULTIPLIER)
    return intercept


def exposure(inputs):
    assert (7*2*100*6+2*99)*RISK < DEBIT
    first, trimmed = inputs[-2:]
    paired = campaign.paired
    omitted = D(4*(paired.START % paired.WHEEL))/paired.START
    assert trimmed+omitted/first < MAX_SHORTFALL
    assert mass.sign_bound() <= QUARTER_SHORTFALL
    charge, coefficient = gram_witness()
    intercept = (tangent()-charge+arb(str(RISK)).log())/arb(MULTIPLIER)
    slope = coefficient/arb(MULTIPLIER)
    print("Total mass intercept and slope", intercept.str(18), slope.str(18))
    return arb(str(first)), intercept, slope


def removal(n, terms):
    first, intercept, slope = terms
    a = (-first/2).exp()
    second = 1-2*mass.sample.SIZE**2*arb(str(QUARTER_SHORTFALL))/n
    floors = []
    for risk in (arb(0), arb(str(MAX_SHORTFALL))):
        early = 1-2*campaign.paired.POPULATION*risk/n
        total = intercept+slope*risk
        assert early > second > 0 and total > first
        rate = (early-second)*(1-a)+second*(1-(-total/2).exp())
        ticks = (rate*10**9).floor().unique_fmpz()
        assert ticks is not None
        floors.append(D(int(ticks))/10**9)
        print("n, shortfall, endpoint rate", n, risk.str(8), rate.str(18))
    return min(floors)


def study():
    with redirect_stdout(None):
        inputs = cyclic.schedule_inputs()
        previous = [entry for entry in quarter.study() if entry[0] == "joint"]
    terms = exposure(inputs)
    day = D(cyclic.EXTRA_SECONDS)/campaign.YEAR
    schedules = []
    for (_, ref, fee), cap in zip(previous, (1_570_382, 1_586_320), strict=True):
        n = ref.intended
        rate = removal(n, terms)
        with redirect_stdout(None):
            base = campaign.prior.phase.build(4, ref.density, campaign.carry.prices())
            _, _, _, _, _, fill, gross = campaign.budget.cycle(
                n, ref.density, inputs[0], base.old_price, campaign.PLAN)
        args = (ref, inputs, n, rate)
        prior = cyclic.capped_plan(*args, cap-1, fill, gross, mass.DEBIT+DEBIT)[0]
        plan, slow, excess, loss = cyclic.capped_plan(*args, cap, fill, gross, mass.DEBIT+DEBIT)
        assert prior.score < ref.score <= plan.score
        old = ref.price(cyclic.MIXED, cyclic.PLAIN).total+fee
        bill = plan.price(cyclic.MIXED, cyclic.PLAIN)
        cost = bill.total+fee+day
        saved = old-cost
        assert saved >= 30
        print("Density, rate, cap, retries, slow, excess and loss",
              ref.density, rate, cap, plan.retries, slow, excess.str(15), loss)
        print("Prior cap score, target, score", *(round(v, 15) for v in
              (prior.score, ref.score, plan.score)))
        print("Initial, retry, fixed, screen plus days, total, savings, %, speedup",
              *(round(v, 9) for v in (bill.primary, bill.retries, bill.fixed, bill.screen+fee+day,
                                     cost, saved, 100*saved/old, old/cost)))
        schedules.append((plan, fee+day))
    return schedules


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable probability and price checks")
    with localcontext() as context, ctx.workprec(192):
        context.prec = 60
        controls()
        study()
