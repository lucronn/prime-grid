"""Reprice final-screen slot selection against the archived four-receipt tariff."""

from contextlib import redirect_stdout
from dataclasses import replace
from decimal import Decimal as D, localcontext, ROUND_FLOOR
from functools import cache
from itertools import pairwise, product
from math import prod

from flint import arb, ctx

import gfn_wave_valuation as wave
from gfn_joint_exposure import campaign, cyclic, mass, exposure, DEBIT
from gfn_wave_supply import SURVIVORS, FIRST, MINIMUM, gram


RECOVERY = campaign.budget.recovery
HEIGHT = D(333_192_839)
DAY = D(86400)/campaign.YEAR
MASS_FLOOR = D(".09674630136322")
INTERCEPT = D(".10413824981602")
SLOPE = D(".43909591818812")
MAX_A = D(".002452")
QUARTER_LOSS = 11_520_000*D(".002046745514357")
DUMMY = D(".06")
EXTRA_RISK = D("1e-8")
VARIANCE = D(".253")


def upper(trials, numerator, denominator):
    """Use an outward endpoint and verify the actual log tail in Arb."""
    bound = gram.endpoint(D(numerator)/denominator, trials, True)+D("1e-28")
    x = arb(numerator)/denominator
    y = arb(str(bound))
    kl = x*(x/y).log()+(1-x)*((1-x)/(1-y)).log()
    assert x < y < 1 and trials*kl > arb(10**9).log()
    return bound


def final_survival():
    size, _, positive, moment = gram.OBSERVED[83]
    turns, scale = gram.strata(False)
    h = upper(gram.DRAWS, size, gram.DRAWS)*len(turns)*gram.ALLOWED/scale
    pos = upper(gram.ROWS, positive, size*gram.ROWS)
    pairs = gram.ROWS//2
    square = upper(pairs, moment, size*size*pairs)
    stake = D(".05")
    base = (-stake*pos+((1-stake).ln()+stake)*square.sqrt())*gram.POPULATION/MINIMUM
    excess = (1-(base+gram.RISK.ln()/size).exp())/(2*stake)
    sample = mass.sample
    fraction = upper(sample.TRIALS, sample.OBSERVED[0], sample.TRIALS)
    quarter = (fraction*sample.BLOCKS*sample.ALLOWED+sample.PERIOD)/sample.START
    assert 5*gram.RISK < EXTRA_RISK and min(SURVIVORS) >= MINIMUM
    assert h+quarter < D(".12") and excess < D(".05")
    log_late = -h*(D(".5")+excess)-quarter-D(1)/(2*((1 << 55)-1))
    rate = D(".565536617754")*log_late.exp()
    floor = rate.quantize(D("1e-10"), rounding=ROUND_FLOOR)
    assert (1+D(34912)/(FIRST-1))/4 < VARIANCE and floor < rate
    print("Upper H, sign excess, upper J, lower combined survival",
          *(round(x, 11) for x in (h, excess, quarter, floor)))
    return floor


def limits(size):
    """Invert the 79–83 survivor tail by bisection instead of solving the quadratic."""
    mean = D(size)-D(".0472")*max(0, size-D(7_200_000)*MAX_A)
    variance = D(".501")*size
    step = D(size)/(1 << 55)
    level = D(10**10).ln()

    def passes(count):
        diff = count-mean
        return diff > 0 and diff*diff > 2*level*(variance+step*diff/3)

    lo, hi = 0, 2*size+1
    assert not passes(lo) and passes(hi)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if passes(mid):
            hi = mid
        else:
            lo = mid
    assert passes(lo+1) and not passes(lo)
    return min(lo, size)


def missing(targets, rate):
    gaps = [rate*count-t for t, count in zip(targets, SURVIVORS, strict=True)]
    assert min(gaps) > 0
    return sum(VARIANCE*m/(4*g) for m, g in zip(SURVIVORS, gaps, strict=True))


def width(k, targets, widths):
    boundaries = [0]+[min(k, t) for t in targets]
    assert boundaries[-1] == k and boundaries == sorted(boundaries)
    return sum(w*(end-start) for w, (start, end) in zip(widths, pairwise(boundaries), strict=True))


def slot_prices(case, old, fees, widths, groups, tags):
    n, cap = case.intended, case.jobs
    targets = [min(n, c*466//1000) for c in campaign.PLAN.counts]
    shortage = missing(targets, D(".565536617754"))
    with redirect_stdout(None):
        base = campaign.prior.phase.build(4, case.density, campaign.carry.prices())
        _, _, _, lost, credit, _, _ = campaign.budget.cycle(
            n, case.density, widths, base.old_price, campaign.PLAN)
    assert shortage < lost and width(n, targets, widths)-shortage*widths[0] > credit
    paid = [max(0, cap-limits(n-t)) for t in targets[:-1]]+[cap]
    blocks = wave.upper_blocks(cap, [limits(min(n, m)) for m in groups])
    bits = width(cap, paid, widths)
    assert (bits, blocks) == tags
    new = replace(case, width=bits, high=blocks)
    saving = old.price(*fees).total-new.price(*fees).total-DAY
    print("Slots, missing, old missing, net saved", round(shortage, 10), round(lost, 10),
          round(saving, 10))
    return saving


def exposure_sum(k):
    return min(((INTERCEPT+SLOPE*a)*(k-QUARTER_LOSS)
                +MASS_FLOOR*(QUARTER_LOSS-7_200_000*a))/2 for a in (D(0), MAX_A))


@cache
def checkpoints(cap):
    retries, slow = RECOVERY.capacities(cap, RECOVERY.PAIRED)
    limits = (retries+5000, slow)
    previous = D(1)
    rows = []
    for gap in RECOVERY.GAPS:
        k = cap-gap
        assert 81*k <= RECOVERY.slow_limit(k)
        risk = RECOVERY.pressure(k, RECOVERY.PAIRED, limits, D(1))[0]
        assert 0 <= risk <= previous
        rows.append((k, previous-risk, exposure_sum(k)))
        previous = risk
    return limits, rows


def proposal(case, cap, widths, rate, groups, tick):
    targets = [min(cap, tick*m//1000) for m in SURVIVORS]
    if targets[-1] < cap or any(t >= rate*m for t, m in zip(targets, SURVIVORS, strict=True)):
        return None
    shortage = missing(targets, rate)
    p = campaign.budget.models.prime_rate(case.density)
    artificial = p*DUMMY.exp()
    assert p*D(".13").exp() < 1 and (INTERCEPT+SLOPE*MAX_A)/2+widths[0]/HEIGHT < DUMMY
    costs, rows = checkpoints(cap)
    debit = (RECOVERY.RESIDUAL+campaign.budget.TAIL+D("1e-19")+campaign.pool.DEBIT
             +mass.DEBIT+DEBIT+EXTRA_RISK+D("1e-30"))
    score = simple = -debit
    for k, weight, exposure in rows:
        tilt = (exposure+width(k, targets, widths)/HEIGHT)/k
        assert 0 < tilt < DUMMY
        miss = (1-p*tilt.exp())**k
        chord = miss*((1-artificial)**(-k)-1)/k
        simple += weight*(1-miss-artificial*shortage)
        score += weight*(1-miss-min(chord, artificial)*shortage)
    assert simple <= score
    bits = width(cap, targets, widths)
    high = wave.upper_blocks(cap, groups)
    result = replace(case, intended=cap, jobs=cap, width=bits, high=high,
                     score=score, retries=costs[0], low=3*cap)
    return result, tick, targets, shortage, simple, costs[1]


def optimize(case, old, fees, widths, rate, groups):
    @cache
    def best(cap):
        candidates = [proposal(case, cap, widths, rate, groups, t) for t in range(500, 531)]
        return max((x for x in candidates if x), key=lambda x: x[0].score)

    lo, hi = case.jobs-2000, case.jobs+2000
    assert best(lo)[0].score < case.score <= best(hi)[0].score
    print("Best at original cap", best(case.jobs)[1], round(best(case.jobs)[0].score, 15))
    while hi-lo > 1:
        mid = (lo+hi)//2
        if best(mid)[0].score >= case.score:
            hi = mid
        else:
            lo = mid
    plan, tick, targets, shortage, simple, slow = best(hi)
    assert best(lo)[0].score < case.score <= plan.score
    before = old.price(*fees)
    after = plan.price(*fees)
    assert before.fixed == after.fixed and before.screen == after.screen
    saved = before.total-after.total-2*DAY
    print("Cap, tick, targets, shortage", hi, tick, targets, round(shortage, 10))
    print("Previous cap score, required, new score, union score",
          *(round(z, 15) for z in (best(lo)[0].score, case.score, plan.score, simple)))
    print("Bits, blocks, retries, slow", plan.width, plan.high, plan.retries, slow)
    print("Initial, retries, fixed, saved", *(round(v, 10) for v in
          (after.primary, after.retries, after.fixed, saved)))
    return saved


def controls():
    checked = short = direct = 0
    p = D(".04")
    dummy = p*DUMMY.exp()
    sizes = (2, 4, 6, 8)
    weights = (1, 2, 4, 8)
    for flags in product((0, 1), repeat=8):
        active = [i for i, flag in enumerate(flags) if flag]
        for cap in (3, 4, 5):
            targets = [min(cap, x) for x in weights]
            counts = [sum(flags[:i]) for i in sizes]
            loss = max(0, max(t-a for t, a in zip(targets, counts, strict=True)))
            chosen = active[:cap-loss]
            assert len(chosen) == cap-loss
            for k in range(1, cap+1):
                d = min(k, loss)
                real = chosen[:k-d]
                floors = [D(9-i//2)/10000 for i in range(8)]
                total = width(k, targets, (9, 8, 7, 6))
                assert sum(floors[i] for i in real) >= D(total-9*d)/10000
                exposure = exposure_sum(k*1_000_000)/1_000_000
                assert exposure_sum((k-d)*1_000_000)/1_000_000+d*(DUMMY-D(".0009")) >= exposure
                # Each real row receives H/2, with no sign shortfall in this toy panel.
                tilt = (exposure+D(total)/10000)/k
                miss = (1-p*tilt.exp())**k
                lower = 1-miss*(1+D(d)/k*((1-dummy)**(-k)-1))
                union = 1-miss-d*dummy
                actual = 1-prod(1-p*(floors[i]+D(".053")).exp() for i in real)
                assert max(lower, union) <= actual+D("1e-45")
                checked += 1
                short += d > 0
                direct += actual > 0
    # Two future failures can be perfectly correlated at a single fresh gate.
    # With two equal marginals 1/4, a joint hit of 1/4 changes success by 3/16.
    assert D(1)/4-(D(1)/4)**2 == D(3)/16 < D(4)/16
    # The late result of a second row can control the first row's terminal thinning.
    # If both pass locally with probability 1/2 each, make row one prime only
    # when row two fails. Given both pass, the unconditional 1/4 divided by 1/2 fails.
    outcomes = list(product((0, 1), repeat=2))
    hits = [(a, b, a and not b) for a, b in outcomes]
    assert sum(r for _, _, r in hits) == 1 and not hits[-1][2]
    print("Checkpoint controls, short, nonempty", checked, short, direct)


def study():
    controls()
    rate = final_survival()
    with redirect_stdout(None):
        wave.certify()
        widths, _, suffix, _, _, groups = wave.groups()
        inputs = cyclic.schedule_inputs()
        terms = exposure(inputs)
    assert inputs[-2] >= MASS_FLOOR
    assert terms[1] > arb(str(INTERCEPT)) and terms[2] > arb(str(SLOPE))
    plans, fees, screen_cut = wave.prices()
    assert fees[1] > fees[0] > 0
    late = [limits(t) for t in groups]
    print("Widths and late valuations", widths, late)
    tags = [(720353240922, 8198737), (722147738571, 8247705)]
    for (case, extra), expected, check in zip(plans, (D("112812.853202"), D("113940.192066")),
                                             tags, strict=True):
        paid = case.jobs
        boundaries = [max(0, paid-s) for s in suffix]+[paid]
        old = replace(case, width=width(paid, boundaries, widths), high=wave.upper_blocks(paid, groups))
        total = old.price(*fees).total+extra-screen_cut
        assert round(total, 6) == expected
        print("Density, old, full screen", case.density, round(total, 10),
              round(old.price(*fees).screen+extra-screen_cut, 10))
        slots = slot_prices(case, old, fees, widths, groups, check)
        final = optimize(case, old, fees, widths, rate, late)
        for name, gain in (("Slots", slots), ("Final", final)):
            print(name, "total, net saving, %, speedup",
                  *(round(v, 10) for v in (total-gain, gain, 100*gain/total, total/(total-gain))))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable campaign checks")
    with localcontext() as decimal, ctx.workprec(192):
        decimal.prec = 60
        study()
