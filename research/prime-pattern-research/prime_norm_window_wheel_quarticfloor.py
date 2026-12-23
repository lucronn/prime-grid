"""Throughput ceilings for the quartic model using two resource prices."""

from decimal import Decimal as D, localcontext
from itertools import accumulate, combinations, product
from math import expm1, floor, log, log1p

from prime_norm_window_wheel_quarticbatch import ENDS, EXPECTED, fifo, q


KMAX = 80
LN2 = log(2)
PHASE = D("0.8e-9")
REFERENCE = D("137362.43")


def prime_mass(k):
    return 2**k/(k*LN2-1.1)


def cpu(k, weight, start, assigned, phase=PHASE):
    z = k*LN2-1.1
    f = prime_mass(k)
    delta = f-prime_mass(start)
    derivative = f*LN2*(1-1/z)
    if assigned:
        derivative = (delta+k*derivative)/start
        delta *= k/start
    unit = float(phase)*weight
    return unit*delta, unit*derivative


def inverse(target, left, right):
    assert target(left) <= 0 <= target(right)
    for _ in range(48):
        mid = (left+right)/2
        if target(mid) < 0:
            left = mid
        else:
            right = mid
    return (left+right)/2


def cap(exponent):
    return float(q.EULER)/(4*exponent+1)


def homogeneous(counts, price, assigned=False, phase=PHASE):
    weight = q.BIN/max(counts)
    gpu = float(price)*(4*q.START-1)
    alpha = cap(q.START)
    def cost(k):
        return cpu(k, weight, 17, assigned, phase)[0]

    def hazard(k):
        return -log1p(-alpha*k)

    k = inverse(lambda x: cost(x)-gpu, 17, KMAX)
    smooth = hazard(k)/gpu
    slope = alpha/(1-alpha*k)/cpu(k, weight, 17, assigned, phase)[1]
    assert 0 < slope < smooth
    for i in range(17*64, KMAX*64+1):
        x = i/64
        assert hazard(x) <= hazard(k)+slope*(cost(x)-gpu)+1e-18
    # Price the neighboring integer depths, then compare all pure and paired plans.
    a = floor(k)
    share = (gpu-cost(a))/(cost(a+1)-cost(a))
    integer = ((1-share)*hazard(a)+share*hazard(a+1))/gpu
    depths = range(17, KMAX+1)
    best = max(hazard(d)/max(gpu, cost(d)) for d in depths)
    for i, j in combinations(depths, 2):
        if cost(i) <= gpu <= cost(j):
            ratio = (gpu-cost(i))/(cost(j)-cost(i))
            best = max(best, (hazard(i)*(1-ratio)+hazard(j)*ratio)/gpu)
    assert abs(best/integer-1) < 1e-13 and integer <= smooth
    print("balanced k, GPU days, upper share, continuous and integer years, 1y odds",
          k, gpu/86400, share, log(2)/(smooth*q.YEAR), log(2)/(integer*q.YEAR),
          -expm1(-smooth*q.YEAR))
    return k


def resource_prices(counts, price, assigned, start, k_hint, phase=PHASE):
    # Choose a plausible marginal bin, without relying on optimality for the bound.
    threshold = log(2)/(cap(q.START)*(start if assigned else k_hint))
    prefix = list(accumulate(counts))
    j = next(j for j, n in enumerate(prefix) if n >= threshold)
    weight = (j+1)*q.BIN/prefix[j]
    a = q.START+j*q.BIN
    g = float(price)*(4*a-1)
    k = inverse(lambda x: cpu(x, weight, start, assigned, phase)[0]-g, start, KMAX)
    b = cap(a)/(1-KMAX*cap(a))
    lam = b/cpu(k, weight, start, assigned, phase)[1]
    beta = b*k/g-lam
    assert min(lam, beta) > 0
    return D(str(lam)), D(str(beta)), j


def support(count, j, price, lam, beta, assigned, start, phase=PHASE):
    # Bound the shortfall of the two-resource line by the value of one raw label.
    a = q.START+j*q.BIN
    g = price*(4*a-1)
    alpha = q.EULER/(4*a+1)
    b = alpha/(1-KMAX*alpha)
    weight = q.BIN/count
    def derivative(k):
        c, slope = cpu(k, weight, start, assigned, phase)
        if assigned:
            return float(lam)*(k*slope-c)-float(beta*g)
        return float(lam)*slope-float(b)

    t = D(str(inverse(derivative, start, KMAX)))
    ln2 = D(2).ln()
    z = t*ln2-D("1.1")
    f = (t*ln2).exp()/z
    initial = D(str(start))
    delta = f-(initial*ln2).exp()/(initial*ln2-D("1.1"))
    slope = f*ln2*(1-1/z)
    if assigned:
        slope = (delta+t*slope)/initial
        delta *= t/initial
    unit = phase*q.BIN/count
    tangent = lam*unit*slope
    intercept = beta*g+lam*unit*delta-tangent*t

    def excess(k):
        value = (b-tangent)*k-intercept
        return value*initial/k if assigned else value

    slack = max(D(0), excess(initial), excess(D(KMAX)))
    # Both endpoints certify the full line after multiplication by k/start.
    for k in (initial, t, D(KMAX)):
        multiplier = k/initial if assigned else D(1)
        assert b*k <= tangent*k+intercept+multiplier*slack+D("1e-35")
    return count*slack


def floor_with_supply(counts, price, assigned, start, hint, phase=PHASE, reference=REFERENCE):
    lam, beta, j = resource_prices(counts, price, assigned, start, hint, phase)
    penalties = [support(n, i, price, lam, beta, assigned, start, phase)
                 for i, n in enumerate(counts) if n]
    total = sum(penalties)
    bounds = [(-(D(".5")-debit).ln()-total)/((lam+beta)*q.YEAR)
              for debit in (D(0), fifo.LOSS)]
    print("assigned, start, bin, lambda, beta, charged bins, slack, no-loss and debited years",
          assigned, start, j, float(lam), float(beta), sum(x > 0 for x in penalties),
          float(total), *(float(x) for x in bounds), "max saving pct, speed",
          float(100*(1-bounds[0]/reference)), float(reference/bounds[0]))
    return bounds


def checks(counts):
    # A fully covered nonempty bin has mass 4096. Each clipped end costs at most one bin.
    prefix = [0]+list(accumulate(q.BIN if n else 0 for n in counts))
    for left in range(len(counts)):
        for right in range(left, len(counts)):
            minimum_length = 1 if left == right else (right-left-1)*q.BIN+2
            mass = prefix[right+1]-prefix[left]
            assert mass <= minimum_length+8192
            assert 8*(mass-minimum_length) <= 100000
    print("histogram bins, maximum, total and intervals", len(counts), max(counts),
          sum(counts), len(counts)*(len(counts)+1)//2)
    # Correlated survivor counts with exactly the fixed marginal exposure.
    trials = 0
    for n in range(1, 7):
        for mask in product((0, 1), repeat=n):
            for quota in range(1, n+1):
                filled = [min(quota, x) for x in (sum(mask), n-sum(mask))]
                assert sum(filled) <= n
                average_miss = sum(.9**m for m in filled)/2
                assert average_miss+1e-14 >= .9**(sum(filled)/2)
                trials += 1
    # A free look picks the surviving half and violates a preassignment charge.
    selected = [max(mask) for mask in ((1, 0), (0, 1))]
    assert sum(selected)/2 > .5
    print("survival checks, selected vs preassigned", trials, sum(selected)/2, .5)


def experiment(counts):
    prefix = list(accumulate(counts))
    assert [prefix[end-1] for end in ENDS] == EXPECTED
    batches = [(end, min(n*153*92//56000, 2351260), n*153*92//56000)
               for end, n in zip(ENDS, EXPECTED, strict=True)]
    score = fifo.probability(prefix, batches, 56)[0]
    reference = fifo.timing(batches, 56, .8, 24)[0]
    assert score > D(".5") and abs(reference-REFERENCE) < D(".005")
    print("reproduced years and score", reference, score)
    checks(counts)
    for norm in (24, 33, None):
        price = fifo.prices(norm)[0]
        print("normalizer, square ms", norm, price*1000)
        hint = homogeneous(counts, price)
        if norm == 24:
            blind = homogeneous(counts, price, True)
            adaptive = floor_with_supply(counts, price, False, 17, hint)
            preassigned = floor_with_supply(counts, price, True, 17, blind)
            assert adaptive[0] > D(".9")*reference
            assert adaptive[0] < preassigned[0] < reference
            floor_with_supply(counts, price, False, 18.5, hint)


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 44
        experiment(fifo.rebuild())
