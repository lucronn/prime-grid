"""Adaptive proposal count and first-strike selection on a hidden prime progression."""
from fractions import Fraction
from itertools import product
from math import comb, gcd, prod
from random import Random
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_order_new_theta36_axis import D_BITS, PROPOSALS, bounds, sparse
from grid_order_new_theta36_rowjump import TWO, prove
from grid_order_new_theta36_rowmask import GUESSES, verify_theta, wheel
from grid_strip_holdout import small_primes


BASE = 160_500_000
SMALL = 100_000
REVEAL = 14_000_000
DEPTH = 50
SIZE = 1 << 44
MARGIN = 600_000
K = 1 << 21
CAP = 2_585_690


def sample_size(base, step, small):
    """Eliminate from the budget the density gain already supplied by the step."""
    ratio = Fraction(1)
    for p in small:
        if step % p == 0:
            ratio *= Fraction(p-1, p)
    return int(base*ratio)


def proposal_bound():
    small = list(small_primes(SMALL))
    primorial = prod(small)
    assert primorial.bit_length() <= 145_000
    assert arb(primorial)/prod(p-1 for p in small) < 22
    mean = BASE*arb(prod(p*p-1 for p in small))/primorial**2
    assert BASE*TWO**(145_000+107-D_BITS) < TWO**-800
    print("Mean before rounding, minimum percent saved",
          mean.str(14), (100*(1-(mean+TWO**-800)/PROPOSALS)).str(12))
    sample = bounds(44, DEPTH)
    lower_mean = (BASE-22)/sample.high
    delta = arb("0.001")
    reference = lower_mean*(1-delta)
    assert reference > CAP
    loss = ((-(reference-CAP)**2/(2*reference)).exp()
            + lower_mean*sample.survivor_mse/(4*delta*CAP))
    # The previous positive calculation reserves 400 D_S for thin screens alone.
    assert loss < 400*sample.survivor_mse
    assert sample.lower(CAP) > arb("0.5")
    print("Adjusted shortage loss, previous reserve, retained lower",
          loss.str(12), (400*sample.survivor_mse).str(12), sample.lower(CAP).str(15))


def cost():
    """Upper center and one-sided L2 deviation on the independent projective model."""
    log2 = TWO.log()
    b = arb(REVEAL).log()
    y = DEPTH*log2
    low, high = wheel(b)
    end_low, end_high = wheel(y)
    # Expected survivors <= area/C_x, including the change from p to p+1.
    area = BASE*(1+arb(2)/SMALL)
    assert (arb(1)/SMALL).exp() < area/BASE
    assert (arb(1)/(2*SMALL**2)).exp()-1 < arb(1)/SMALL**2
    maximum = area/low
    assert maximum < arb(REVEAL)/2
    minimum = area/end_high
    sigma = (maximum+maximum**2*(arb(1)/SIZE+arb(1)/SMALL**2)).sqrt()

    # Partial summation as in the row-mask calculation, with weight 2 log2(p)-21.
    plus, minus = area*b/low, area*b/high
    linear = plus - area*y/end_high + plus*(y/b).log()
    integral = plus/REVEAL*(1/b-1/b**2+2/b**3)
    quadratic = minus*(area/(REVEAL*high)-area/(TWO**DEPTH*end_low)-integral)
    assert quadratic > 0 and b > arb(K).log()
    linear_weight = 2*linear/log2 - 21*(area/high-area/end_low)
    quadratic_weight = quadratic*(2/log2-21/b)
    central = 3*linear_weight-2*quadratic_weight
    weight = 2*DEPTH-21
    reciprocal = (end_high/low).log()
    deviation = weight*((maximum-minimum).sqrt() + 3*sigma*reciprocal)

    # Nonconstant Fourier terms summed over whole adaptive histories.
    theta = arb("1.0005")*REVEAL
    assert (2+arb(1)/SMALL).log()/log2 < arb("1.0001")
    first = theta/log2 + arb("1.0001")*theta/arb(SMALL).log()
    later = (4+arb(4)/REVEAL)*K*reciprocal/log2
    # Also cover the shortened slope V <= D/2^106 used for parity markers.
    smooth_bits = D_BITS-145_000-107-1-65
    room = 2*smooth_bits-first-later-central
    print("Center, deviation, early and late Fourier costs, remaining bits",
          *(v.str(14) for v in (central, deviation, first, later, room)))
    return central, deviation, room


def ranking():
    central, deviation, room = cost()
    assert GUESSES == 731
    # Switching from a small gcd screen to a full gcd can cost this much in TV.
    coupling = arb(22)/SMALL + TWO**-80
    assert (1+TWO**-60)**2/(1-TWO**-800) < 1+TWO**-57
    for allowance in (1_500_000, 2_000_000, 2_500_000, 3_000_000,
                      4_000_000, 5_000_000, 6_000_000, 7_000_000):
        threshold = central+allowance
        assert threshold+160 < 422_000_000
        eta = (-arb(MARGIN)**2/(2*79*(211_000_000+arb(MARGIN)/3))).exp()
        scale = int(((room-allowance-2*MARGIN-2048)/4).floor().unique_fmpz())
        assert DEPTH < scale < 10_000_000
        assert room >= allowance+2*MARGIN+160+4*scale+1800
        prime = bounds(44, DEPTH).high*(1+TWO**-492)/(scale*TWO.log())
        fail = (deviation/allowance)**2
        inflation = (1+TWO**-55)/(1-eta)
        extra = coupling+TWO**-500
        upper = (fail+GUESSES*prime)*inflation+extra
        necessary = int((((arb("0.5")-extra)/inflation-fail)/prime).ceil().unique_fmpz())
        assert upper < arb("0.5")
        print("Allowance, selector level, Bernstein, stop upper, percent upper, necessary",
              allowance, scale, eta.str(12), fail.str(10), (100*upper).str(12), necessary)


def directions(p):
    """At (0,0) each of the p+1 possible directions receives equal weight."""
    u, v = np.indices((p, p))
    prob = np.empty((p+1, p, p))
    for t in range(p):
        prob[t] = (u+t*v) % p == 0
    prob[p] = v == 0
    prob[:, 0, 0] = 1/(p+1)
    assert np.allclose(prob.sum(axis=0), 1, rtol=0, atol=2e-15)
    transform = np.fft.fft2(prob)/p**2
    coeff = np.abs(transform)
    assert np.allclose(coeff[:, 0, 0], 1/(p+1), rtol=0, atol=2e-15)
    actual = np.sort(coeff.reshape(p+1, -1)[:, 1:], axis=0)
    assert np.max(abs(actual[:-1]-1/(p*(p+1)))) < 2e-15
    assert np.max(abs(actual[-1]-1/(p+1))) < 2e-15
    if p <= 11:
        for active in product((False, True), repeat=p):
            chosen = transform[:-1][list(active)].reshape(sum(active), p*p)[:, 1:]
            modes = np.abs(chosen).sum(axis=0)+3*np.abs(chosen.sum(axis=0))
            assert modes.max() <= 4/(p+1)+2e-15
    return prob


def exact_history():
    """Exhaust one CRT box. Independently sum all histories from uniform directions."""
    primes = (3, 5, 7)
    addresses = (0, 1, 4, 6, 7, 11, 25, 25)
    period = prod(primes)
    axis = np.arange(period)
    tables = [directions(p) for p in primes]
    for p in (11, 13, 17, 41):
        directions(p)
    observed = {}
    ideal = {}
    count = 0
    for drawn in product(*(range(p+1) for p in primes)):
        probability = np.ones((period, period))
        remaining = list(addresses)
        history = []
        for p, direction, table in zip(primes, drawn, tables, strict=True):
            probability *= table[direction][np.ix_(axis%p, axis%p)]
            keep = [t for t in remaining if t%p != direction]
            hit = len(keep) < len(remaining)
            history.append(direction if hit or p == 3 else None)
            remaining = keep
        key = tuple(history)
        observed[key] = observed.get(key, 0)+probability.mean()
        ideal[key] = ideal.get(key, 0)+Fraction(1, prod(p+1 for p in primes))
        count += 1
    assert sum(ideal.values()) == 1
    assert max(abs(observed[h]-float(value)) for h, value in ideal.items()) < 1e-14
    print("CRT pairs, direction tuples, distinct histories", period**2, count, len(ideal))


def selberg_control():
    """Check the weighted square for nonstandard, divisor-closed support."""
    primes = (11, 13, 17, 19, 23, 29)
    choices = (2, 4, 3, 7, 9, 5)
    alpha = [Fraction(c, p+1) for c, p in zip(choices, primes, strict=True)]
    subsets = [tuple(j for j, on in enumerate(flags) if on)
               for flags in product((0, 1), repeat=len(primes))]
    odds = {s: prod((alpha[j]/(1-alpha[j]) for j in s), start=Fraction(1))
            for s in subsets}
    for cutoff in (1, 17, 100, 1200, 20000, 10**9):
        allowed = [s for s in subsets if prod(primes[j]**2 for j in s) <= cutoff*8**len(s)]
        total = sum(odds[s] for s in allowed)
        coeff = {}
        for s in allowed:
            top = sum(odds[t] for t in allowed if set(s) <= set(t))
            coeff[s] = (-1)**len(s)*top/(total*prod(alpha[j] for j in s))
        assert coeff[()] == 1 and max(map(abs, coeff.values())) == 1
        mean = Fraction()
        for active in subsets:
            probability = prod(a if j in active else 1-a for j, a in enumerate(alpha))
            square = sum(c for s, c in coeff.items() if set(s) <= set(active))**2
            assert square >= int(not active)
            mean += probability*square
        assert mean == 1/total
    print("Weighted Selberg supports, exact event subsets", 6, len(subsets))


def reduced():
    """On each line compare with the same fixed-length address stream."""
    rng = Random(13_809_377)
    q, x = 2**61-1, 2**180
    assert fmpz(q).is_prime() and q**3 > 3*x
    d = (x+q-1)//q
    primes = list(small_primes(3001))
    small = list(small_primes(97))
    wheel_value = prod(primes)
    fixed, adaptive, cap = 375, 354, 15
    proposed = [0, 0]
    survivors = [0, 0]
    means = [Fraction(), Fraction()]
    proofs = [0, 0]
    lines = 256
    for _ in range(lines):
        step = rng.randint(1, d >> 70)
        while True:
            start = 1+q*(d+rng.randrange(d))
            if gcd(start, step) == 1:
                break
        stride = q*step
        offers = [rng.randrange(2**14) for _ in range(fixed)]
        take = sample_size(adaptive, step, small)
        pools = [sparse(start, stride, 2**14, s, primes) for s in (offers, offers[:take])]
        direct = [i for i in offers if gcd(start+i*stride, wheel_value) == 1]
        assert pools[0] == list(dict.fromkeys(direct))
        assert pools[1] == pools[0][:len(pools[1])]
        assert pools[1] == list(dict.fromkeys(i for i in offers[:take]
                                             if gcd(start+i*stride, wheel_value) == 1))
        truth = {i for i in pools[0] if fmpz(start+i*stride).is_prime()}
        for j, pool in enumerate(pools):
            proposed[j] += (fixed, take)[j]
            size = len(pool)
            survivors[j] += size
            count = sum(i in truth for i in pool)
            tests = min(cap, size)
            means[j] += 1-Fraction(comb(size-count, tests), comb(size, tests))
            for i in pool[:cap]:
                n = start+i*stride
                if pow(2, (n-1)//2, n) == (1 if n%8 in (1, 7) else n-1):
                    certified = prove(n, [q], 0, rng.randrange(1, n))
                    assert certified and i in truth
                    proofs[j] += 1
                    break
                assert i not in truth
    print("Fixed, adjusted proposals / survivors / expected wins / certified wins",
          proposed, survivors, [round(float(x), 6) for x in means], proofs)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    started = process_time()
    verify_theta((SMALL, REVEAL))
    proposal_bound()
    ranking()
    exact_history()
    selberg_control()
    reduced()
    print("CPU seconds", round(process_time()-started, 3))
