"""Adaptive statistical forecasts after the first two metered occupancy bands."""

from fractions import Fraction
from itertools import product
from math import comb, factorial

from flint import arb, arb_poly, ctx

from prime_norm_prefix import H
from prime_norm_window_sampler_forecast import N, START_BITS, TOP, WIDTH, SEGMENTS


MEAN = 216_362_690
SD = 231_000
WINDOW = 100_000
PROBES = 1024+2
LIMIT = 1_410_000
STEP = 128


def inherited():
    assert N == 768*16384 and START_BITS == 219_000_000 and TOP == 2**32
    two = arb(2)
    exceptional = two**-39+(SEGMENTS-1)*two**-128+arb("1.328e-10")
    return 32*32*arb(".29")*N, exceptional


def early_loss(slack, penalty):
    assert slack > 0
    return arb(SD**2)/(SD**2+slack**2)+arb(616)/penalty


def path_tail(variance, jump, reserve):
    s = arb(reserve)/variance
    log_bound = variance*((s*jump).exp()-1-s*jump)/jump**2-s*reserve
    return log_bound.exp()


def next_band(n, first):
    """The first-hit comparison and the stronger repeated-observation input."""
    original, fixed = inherited()
    two = arb(2)
    log2 = two.log()
    err = 1/(2*(32*log2)**2)
    ratio = (1+err)/(1-err)
    assert n <= 100_000
    inflation = 2+1/(1-100_000/two**32)
    assert 1/(arb.const_euler().exp()*(40*log2+1/(80*log2))) > arb(".0202")
    if first:
        rate = inflation*(32-32/ratio+32*ratio*(arb(40)/32).log())
        assert rate < arb("21.661")
    else:
        rate = inflation*arb("8.11")
        assert rate < arb("24.331")
    if n <= 65536:
        extra, level, reserve, penalty = 45000, 25000, 220000, 50000
    else:
        extra, level, reserve, penalty = 35000, 15000, 200000, 20000
    stop = START_BITS-WINDOW-2*(extra+level)-2000
    slack = stop-MEAN-n*rate-reserve-penalty
    missed_variance = original+40*n*arb("8.11")
    transfer = (1+two**-450)*(1+missed_variance/extra**2)
    tail = path_tail(original+n*57*rate, 57, reserve)
    proposals = 2/(arb(".0202")*level*log2)
    risk = fixed+early_loss(slack, penalty)+transfer*(tail+proposals)
    print("first, per-prime or slot limit, charge per unit, stop, slack, upper",
          first, n, float(rate), stop, float(slack), float(risk))
    return risk


def overlap():
    """Exclude exceptional wrap cells for all future adaptive address sequences."""
    two = arb(2)
    eps = 1/(2*(32*two.log())**2)
    ratio = (1+eps)/(1-eps)
    assert (ratio*40/32).log() < arb(".23")
    assert 2*SEGMENTS < 2**12 and WIDTH < 2**32
    discrepancy = 3*two**-START_BITS+arb("3.014e-9")**10
    moment = arb(".23")**5/factorial(5)+two**200*discrepancy
    loss = comb(N, 2)*moment/comb(5000, 5)
    log_cost = 18*H/(32*two**32)+PROBES*(5001/two**32+H/(40*two**40))
    pareto = 32*ratio*log_cost.exp()
    assert loss < arb("2e-8") and pareto < 34
    print("bad pair cost, conditional survival coefficient", float(loss), float(pareto))
    return loss


def sum_tail(step, budget, count, tau, a):
    """Round the dominating continuation charge up and convolve the exact bins."""
    offset = tau*a.sqrt()

    def survival(i):
        y = i*step
        z = y+offset
        denom = z+tau*(z*z+(1-tau*tau)*a).sqrt()
        w = y*(y+2*offset)/denom
        if w < 39:
            return arb(1)
        assert w > 39
        return 102/(w+63)

    top = budget//step
    values = [survival(i) for i in range(top+1)]
    probabilities = [x-y for x, y in zip(values, values[1:])]
    base = arb_poly([0]+probabilities)
    result = arb_poly([1])
    while count:
        if count & 1:
            result = (result*base).truncate(top+1)
        count //= 2
        if count:
            base = (base*base).truncate(top+1)
    return 1-result(1)


def deep():
    original, fixed = inherited()
    bad = overlap()
    two = arb(2)
    multiplier = arb("1.8")
    tau = 2*multiplier/arb(18).sqrt()
    enlarged = original+7*LIMIT
    stop = 217_255_000
    assert stop+LIMIT+2*multiplier*enlarged.sqrt()+WINDOW+50 < START_BITS-1000
    slack = stop-MEAN-230000-50000
    transfer = (1+two**-450)*(1+1/multiplier**2)
    path = path_tail(original, 32, 230000)
    continuation = sum_tail(STEP, LIMIT, PROBES, tau, 18*enlarged)
    assert continuation < arb(".260063")
    risk = fixed+bad+early_loss(slack, 50000)+transfer*(path+continuation)
    assert risk < arb(".47836")
    print("deep, rounded tail, prefix transfer, multiplier, two-proposal upper",
          PROBES-2, float(continuation), float(path), float(transfer), float(risk))


def controls():
    """Compare adaptive records with direct independent residue enumeration."""
    from collections import Counter

    primes = (5, 7, 11)
    terminal = Counter()
    weights = {}
    repeats = fresh = 0
    for residues in product(*(range(p) for p in primes)):
        ruled_out = [set() for _ in primes]
        known = {}
        history = []
        mass = Fraction(1)
        for j in range(6):
            query = j+3*sum(history)
            answer = 0
            for k, p in enumerate(primes):
                test = query % p
                if k in known or test in ruled_out[k]:
                    repeats += 1
                else:
                    fresh += 1
                    left = p-len(ruled_out[k])
                    if residues[k] == test:
                        mass /= left
                        known[k] = test
                    else:
                        mass *= Fraction(left-1, left)
                        ruled_out[k].add(test)
                if residues[k] == test:
                    answer = p
                    break
            history.append(answer)
        key = tuple(history)
        terminal[key] += 1
        assert weights.setdefault(key, mass) == mass
    for key, n in terminal.items():
        assert weights[key] == Fraction(n, 385)
    # Independent check of the inverse formula and truncated polynomial power.
    tau = arb(1)/2
    a = arb(10000)
    direct = arb(0)
    dist = [arb(1)]
    for i in range(1, 7):
        lo, hi = arb(0), arb(128*i)
        for _ in range(80):
            w = (lo+hi)/2
            if w+tau*((a+w*w).sqrt()-a.sqrt()) > 128*i:
                hi = w
            else:
                lo = w
        dist.append(102/(lo+63))
    probs = [x-y for x, y in zip(dist, dist[1:])]
    for i, j, k in product(range(6), repeat=3):
        if i+j+k+3 <= 6:
            direct += probs[i]*probs[j]*probs[k]
    assert abs(1-direct-sum_tail(128, 768, 3, tau, a)) < arb(2)**-65
    print("tiny terminal records, known tests, fresh tests", len(terminal), repeats, fresh)


if __name__ == "__main__":
    with ctx.workprec(128):
        # Log product error |e(t)| <= 1.1/t^2 and two partial summations.
        assert 1/(2*arb(2).log()**2-arb(1)/32**2) < arb("1.1")
        assert 3*arb("1.1")/32 < arb(".11")
        assert arb("2.2")*(1+(arb(LIMIT+1)/32).log()) < 27
        controls()
        assert next_band(65536, True) < arb(".13049")
        assert next_band(88000, True) < arb(".45046")
        assert next_band(78000, False) < arb(".43824")
        deep()
