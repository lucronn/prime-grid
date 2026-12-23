"""Plan a fixed quartic streaming queue and bound the expected loss from empty slots."""

from decimal import Decimal as D, localcontext
from itertools import accumulate, product
from math import ceil, exp, expm1, floor, log1p, sqrt

import prime_norm_window_wheel_quarticprice as q
import prime_norm_window_wheel_quarticstrip as strip


STARTS = (2, 3, 4, 5, 6, 8, 12, 16, 24, 32, 64)
RULES = ("flat", "double", 16, 32, 64)
UTIL = (88, 90, 92, 94, 96, 97, 98, 99)
LOSS = q.LOST+D(2)**78*D(-80).exp()
READ = D(3*2**20)/strip.m.RATE
SLOTS = strip.LENGTH//q.BIN
RAW = strip.LENGTH*len(q.VS)
BASE = D(2001)+D(RAW)/1000+D(4**17)/4_000_000+75*86400+READ+D(8*RAW)/strip.m.RATE
HANDOFF = D("1.060")+D(8)/strip.m.RATE


def rebuild():
    groups = q.breakdown(q.census(q.prepare()), 2, 1 << 17)
    assert q.horizon(groups, D(1)) == 304
    counts = [values[0] for values in groups]
    assert len(counts) == SLOTS and sum(counts) == strip.SURVIVORS
    assert sum(counts[:305]) == 7708700
    return counts


def prices(normalizer):
    primary = strip.m.seconds(strip.m.SHORT, False)
    replay = strip.m.seconds(102*strip.m.UNIT, False)
    if normalizer:
        primary *= D(21)/normalizer
        replay *= D(33)/normalizer
    return primary+READ, BASE+D("1.090")+(strip.MAXIMUM-2)*replay


def publication(k, ns):
    # Rebuild all primes for each batch, even when the batch is short.
    x = 2**k
    count = ceil(x/(D(x).ln()-D("1.1")))
    return D(5*x+10000*count)/10**9, D(str(ns))*q.BIN*count/10**9


def moment_loss(mean, quota, dispersion):
    if quota <= 0:
        return 0, 0
    gap = mean-quota
    if 2*quota <= mean+dispersion:
        first = dispersion*quota/(mean+dispersion)
    else:
        first = (sqrt(gap*gap+dispersion*mean)-gap)/2
    second = dispersion*quota*quota/(mean+dispersion) if gap >= 0 else float("inf")
    return first, second


def lower_score(hazard, highest, first, second):
    if hazard <= 0:
        return -float(LOSS)
    success = -expm1(-hazard)
    miss = exp(-hazard)
    chord = success*highest*first/hazard
    quadratic = miss*highest*first+(success-hazard*miss)*(highest/hazard)**2*second
    return success-min(chord, quadratic)-float(LOSS)


def plans(counts, k, ns, normalizer, *, charges=None):
    setup, slope = map(float, publication(k, ns))
    if charges is None:
        charges = (*prices(normalizer), HANDOFF)
    primary, fixed, handoff = map(float, charges)
    slots = len(counts)
    highest = -log1p(-k*float(q.EULER)/(4*q.START+1))
    costs = [0]+[(4*q.last(i)-1)*primary for i in range(slots)]
    hazards = [0]+[-log1p(-k*float(q.EULER)/(4*q.last(i)+1)) for i in range(slots)]
    prefix = [0]+list(accumulate(counts))
    means = [n*15.3/k for n in prefix]
    for utilization in UTIL:
        ceilings = [n*153*utilization//(1000*k) for n in prefix]
        penalties = [moment_loss(m, n, 100) for m, n in zip(means, ceilings)]
        for width, rule in product(STARTS, RULES):
            cpu = gpu = hazard = first = second = 0.
            previous = endpoint = 0
            batches = []
            while endpoint < slots:
                width = min(width, slots-endpoint)
                endpoint += width
                cpu += setup+slope*width
                start = max(gpu, cpu)
                r = ceilings[endpoint]
                f, s = penalties[endpoint]
                first += f
                second += s
                h = hazards[endpoint]
                new_hazard = hazard+(r-previous)*h
                if lower_score(new_hazard, highest, first, second) >= .5:
                    lo, hi = previous, r
                    while lo+1 < hi:
                        mid = (lo+hi)//2
                        partial = hazard+(mid-previous)*h
                        if lower_score(partial, highest, first, second) >= .5:
                            hi = mid
                        else:
                            lo = mid
                    batches.append((endpoint, hi, r))
                    finish = start+(hi-previous)*costs[endpoint]+hi*handoff+fixed
                    yield finish/q.YEAR, utilization, rule, batches
                    break
                batches.append((endpoint, r, r))
                gpu = start+(r-previous)*costs[endpoint]
                previous, hazard = r, new_hazard
                if rule == "double":
                    width = min(64, 2*width)
                elif rule != "flat":
                    width = max(1, min(rule, floor((gpu-cpu-setup)/slope)))


def best_plan(counts, k, ns, normalizer):
    return min(plans(counts, k, ns, normalizer), key=lambda item: item[0])


def checks():
    queues = laws = 0
    for raw, slots in product(product(range(4), repeat=3), repeat=2):
        available = skipped = quota = supplied = deficit = 0
        for arrival, order in zip(raw, slots):
            available += arrival
            quota += order
            supplied += arrival
            for _ in range(order):
                if available:
                    available -= 1
                else:
                    skipped += 1
            deficit = max(deficit, quota-supplied)
            assert deficit == skipped
        queues += 1
    for a, b, numerator in product(range(10), range(1, 20), range(1, 10)):
        if b <= a:
            continue
        mean = (numerator*a+(10-numerator)*b)/10
        var = numerator*(10-numerator)*(b-a)**2/100
        dispersion = var/mean
        for m in (mean, .9*mean):
            for r in range(1, 20):
                first, second = moment_loss(m, r, dispersion)
                x, y = max(0, r-a), max(0, r-b)
                assert (numerator*x+(10-numerator)*y)/10 <= first+1e-12
                assert (numerator*x*x+(10-numerator)*y*y)/10 <= second+1e-12
                laws += 1
    print("toy queues, two-point checks", queues, laws)


def probability(prefix, batches, k, thinning=D(".9"), dispersion=D(100), rate=D(1)):
    # Verify the float search by exact bin endpoint products and decimal moments.
    maximum = -(1-rate*k*q.EULER/(4*q.START+1)).ln()
    chance = D(1)
    first = second = cantelli = D(0)
    previous = 0
    for end, used, bound in batches:
        exponent = q.START+end*q.BIN-1
        prime = rate*k*q.EULER/(4*exponent+1)
        chance *= (1-prime)**(used-previous)
        previous = used
        mean = thinning*17*prefix[end-1]/k
        gap = mean-bound
        if 2*bound <= mean+dispersion:
            first += dispersion*bound/(mean+dispersion)
        else:
            first += ((gap**2+dispersion*mean).sqrt()-gap)/2
        if gap < 0:
            second = D("Infinity")
        else:
            second += dispersion*bound**2/(mean+dispersion)
        if gap+1 > 0:
            cantelli += dispersion*mean/(dispersion*mean+(gap+1)**2)
        else:
            cantelli += 1
    hazard = -chance.ln()
    chord = (1-chance)*maximum*first/hazard
    quadratic = chance*maximum*first+(1-(1+hazard)*chance)*(maximum/hazard)**2*second
    return 1-chance-LOSS-min(chord, quadratic), (chance, first, second, chord, quadratic, cantelli)


def timing(batches, k, ns, normalizer):
    primary, fixed = prices(normalizer)
    setup, slope = publication(k, ns)
    fixed += batches[-1][1]*HANDOFF
    end = batches[-1][0]
    elapsed = fixed+setup+slope*end
    published = len(batches)*setup+slope*end
    squares = 0
    finish = D(0)
    limits = [D("Infinity")]*2
    for i in reversed(range(len(batches))):
        j, used, _ = batches[i]
        before = batches[i-1][1] if i else 0
        squares += (used-before)*(4*(q.START+j*q.BIN-1)-1)
        release = (i+1)*setup+slope*j
        finish = max(finish, fixed+release+squares*primary)
        for pos, goal in enumerate((138000, 137839)):
            limits[pos] = min(limits[pos], (goal*q.YEAR-fixed-release)/squares)
    serial = elapsed+squares*primary
    return (finish/q.YEAR, serial/q.YEAR, published/q.YEAR,
            D(squares)*primary/q.YEAR, *(limit*1000 for limit in limits))


def sensitivity(prefix, batches, k):
    score, (miss, first, second, chord, remainder, union) = probability(prefix, batches, k)
    print("risk terms, no-shortage score, ED, ED², chord, series, union",
          *(round(x, 10) for x in (1-miss-LOSS, first, second, chord, remainder, union)))
    for alpha, var, rate in ((".9", 100, ".99"), (".88", 100, "1"), (".85", 100, "1"),
                             (".9", 200, "1"), (".9", 100, ".5")):
        value = probability(prefix, batches, k, D(alpha), D(var), D(rate))[0]
        print("sensitivity", alpha, var, rate, round(value, 10))
    # A deterministic last-position placement passes the final mean/variance test alone.
    actual = ceil(D(".9")*17*prefix[-1]/k)
    deficit = max(used-max(0, actual-(prefix[-1]-prefix[j-1])) for j, used, _ in batches)
    print("suffix-only counterexample", actual, deficit, batches[-1][1]-deficit)
    print("verified score", score)


def experiment(counts):
    checks()
    prefix = list(accumulate(counts))
    for norm, ns in ((24, .8), (24, 1), (None, .8), (33, .8)):
        winners = []
        for k in range(54, 58):
            elapsed, u, rule, batches = best_plan(counts, k, ns, norm)
            result = timing(batches, k, ns, norm)
            assert abs(float(result[0])-elapsed) < 1e-6
            score, _ = probability(prefix, batches, k)
            assert score >= D(".5")
            j, used, bound = batches[-1]
            fewer = batches[:-1]+[(j, used-1, bound)]
            assert probability(prefix, fewer, k)[0] < D(".5")
            print("plan", norm, ns, k, u, rule, len(batches), used, round(score, 12),
                  *(round(x, 6) for x in result))
            winners.append((elapsed, k, batches, result))
        _, k, batches, result = min(winners)
        print("winner, saved pct, speed", k, round(100*(1-result[0]/result[1]), 6),
              round(result[1]/result[0], 6))
        if norm == 24 and ns == .8:
            print("batches", batches)
            sensitivity(prefix, batches, k)


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 44
        experiment(rebuild())

