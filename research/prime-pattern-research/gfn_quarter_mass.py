"""Simultaneous lower exposure across the four earlier bands and a new partial band."""

from decimal import Decimal as D, localcontext, ROUND_FLOOR
from fractions import Fraction
from itertools import product

from flint import arb, ctx

import gfn_quarter_sample as sample
import gfn_sign_pool as pool
from gfn_sign_pairs import LIMIT, RISK, kl_endpoint


DEBIT = D("8e-9")
LOG_LIMIT = D("25.5")
GRID = D("1e-12")


def sign_bound(observed=sample.OBSERVED):
    """Use the paired positive inner-product certificate at the new sample sizes."""
    m, deficit, peak, positive = observed
    s = sample.ROWS
    maximum = D(peak)/(2*m)+((s/RISK).ln()/(2*m)).sqrt()
    assert maximum <= LIMIT
    variance = kl_endpoint(sample.PAIRS, D(positive)/(m*sample.PAIRS), True)/4
    stake = min(D(".9"), D("1.95")*s/m)
    rate = (1-(-LIMIT*m*stake/s).exp())/LIMIT
    assert 0 < stake < 2 and 0 < rate < 2
    phi = -4*((1-stake/2).ln()+stake/2)
    charge = stake*deficit/(2*s)+m*phi*variance-RISK.ln()
    upper = (1-(-charge/s).exp())/rate+D("1e-40")
    print("Peak, second moment, stake and shortfall upper",
          *(round(v, 15) for v in (maximum, variance, stake, upper)))
    return upper


def streams():
    """Return exact trial counts, observed counts and harmonic normalizers."""
    gram, paired, marks = pool.gram, pool.paired, pool.marks
    turns, factor = gram.strata(False)
    exposure = (Fraction(marks.PROPOSALS, 4)
                +Fraction(paired.TRIALS*paired.START, 4*paired.BLOCKS*paired.TOTIENT)
                +Fraction(gram.DRAWS*factor, len(turns)*gram.ALLOWED))
    trials = marks.PROPOSALS+paired.TRIALS+gram.DRAWS
    accepted = marks.OBSERVED[83][0]+paired.OBSERVED[83].accepted+gram.OBSERVED[83][0]
    assert (trials, accepted) == (2_621_440, 131_041)
    scale = Fraction(sample.BLOCKS*sample.ALLOWED, sample.START)
    return (trials, accepted, trials/exposure), (sample.TRIALS, sample.OBSERVED[0], scale)


def support(terms, multiplier):
    """Tangent lower bound on total mass, valid for any positive multiplier."""
    divergence = subtotal = arb(0)
    for count, hits, factor in terms:
        scale = arb(factor.numerator)/factor.denominator
        x = arb(hits)/count
        c = multiplier*scale/count
        t = 2*x/(1+c+((1+c)**2-4*c*x).sqrt())
        assert 0 < t < x < 1
        divergence += count*(x*(x/t).log()+(1-x)*((1-x)/(1-t)).log())
        subtotal += scale*t
    return divergence, subtotal+(divergence-arb(str(LOG_LIMIT)))/multiplier


def mass_bound(first):
    old, new = streams()
    count, hits, factor = new
    standalone = kl_endpoint(count, D(hits)/count, False)*factor.numerator/factor.denominator
    separate = (first+standalone).quantize(D("1e-14"), rounding=ROUND_FLOOR)
    assert 14*(1+LOG_LIMIT)*(-LOG_LIMIT).exp()+4*RISK < DEBIT
    # The multiplier only selects a tangent. Round the resulting mass down in Arb.
    lo, hi = 1, 1 << 24
    while hi-lo > 1:
        mid = (lo+hi)//2
        divergence, _ = support((old, new), mid)
        if divergence < arb(str(LOG_LIMIT)):
            lo = mid
        else:
            hi = mid
    divergence, combined = support((old, new), lo)
    paired = pool.paired
    omitted = arb(4*(paired.START % paired.WHEEL))/paired.START
    ticks = ((combined-omitted)*10**14).floor().unique_fmpz()
    assert ticks is not None
    joint = D(int(ticks))/10**14
    print("Multiplier, KL, original, separate total, joint total",
          lo, float(divergence), first, separate, joint)
    return separate, max(separate, joint)


def rates(n, first, first_shortfall, second_shortfall, sums):
    early = 1-2*pool.paired.POPULATION*first_shortfall/n
    later = min(early, 1-2*sample.SIZE**2*second_shortfall/n)
    assert 0 < later <= early <= 1
    survival = (-first/2).exp()
    base = (1-survival)*early
    values = [base+later*(survival-(-total/2).exp()) for total in sums]
    return tuple(v.quantize(GRID, rounding=ROUND_FLOOR) for v in [base, *values])


def controls():
    """Check heterogeneity and a case where averaging before multiplying fails."""
    sets = list(product((D(0), D(".25"), D(".5"), D(".75"), D(1)), repeat=2))
    count = failures = 0
    for one, two in product(sets, repeat=2):
        h, k = D(".1"), D(".008")
        survival = sum((-h*a-k*b).exp() for a, b in zip(one, two, strict=True))/2
        wrong = sum((-h*a).exp() for a in one)*sum((-k*b).exp() for b in two)/4
        failures += wrong+D("1e-40") < survival
        first = sum(min(D(".5"), a) for a in one)
        second = sum(min(D(".5"), b) for b in two)
        bound = first*(1-(-h/2).exp())+second*((-h/2).exp()-(-(h+k)/2).exp())
        assert 1-survival+D("1e-40") >= bound
        count += 1
    print("Two-stage controls and unsafe products of averages", count, failures)
    assert failures > 0

    # Heterogeneous Bernoulli observations and independent second counts.
    # Check the product tail at every attained positive log threshold.
    checks = 0
    def law(probabilities):
        weights = [D(1)]
        for p in probabilities:
            weights = [w*(1-p)+v*p for w, v in zip(weights+[0], [0]+weights, strict=True)]
        mean = sum(probabilities)/len(probabilities)
        out = []
        for i, w in enumerate(weights):
            x = D(i)/len(probabilities)
            divergence = D(0)
            if x > mean:
                divergence = x*(x/mean).ln()
                if x < 1:
                    divergence += (1-x)*((1-x)/(1-mean)).ln()
            out.append((len(probabilities)*divergence, w))
        return out

    laws = [law([D(v)/10 for v in probs]) for probs in ((1, 2, 7), (5, 5, 5), (1, 9, 1, 9))]
    for first, second in product(laws, repeat=2):
        joint = [(x+y, p*q) for x, p in first for y, q in second]
        for level in set(x for x, _ in joint if x > 0):
            tail = sum(p for x, p in joint if x >= level)
            assert tail <= (1+level)*(-level).exp()
            checks += 1
    print("Exact finite count tails", checks)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the sampling and exposure checks")
    with localcontext() as decimal, ctx.workprec(192):
        decimal.prec = 60
        controls()
        original = pool.trimmed_mass(83)
        first = pool.paired.certificate(pool.paired.OBSERVED[83]).shortfall
        second = sign_bound()
        sums = mass_bound(original)
        for n in (1_654_046, 1_670_831):
            print("Quota and removal floors", n, *rates(n, original, first, second, sums))
