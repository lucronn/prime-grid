"""Small spectral controls and finite Selberg bounds for the degree-five search."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd, prod

import numpy as np
from flint import arb, ctx

from quadratic_line_bch import W, binomial, tag
from quadratic_line_cubes import B, INDEX_BITS
from selector_checks import walsh
from theta_decode import Field


def envelope(control_primes, power, limit, stats):
    """A small periodic majorant with two simple roots at each prime."""
    period = prod(control_primes)**power
    indices = np.arange(period, dtype=np.int64)
    factors = {1: np.ones(period)}
    g = {1: 1.0}
    safe = np.ones(period, dtype=bool)
    for p in control_primes:
        modulus = p**power
        norm = indices*(indices+1)
        hit = norm % p == 0
        if power == 2:
            hit &= norm % modulus != 0
            stats["overexcluded higher powers"] += int(np.count_nonzero(norm % modulus == 0))
        safe &= ~hit
        h = 2/p if power == 1 else 2*(p-1)/modulus
        eta = (h-hit.astype(float))/(1-h)
        local = h/(1-h)
        assert np.max(np.abs(eta**2-local-(local-1)*eta)) < 1e-12
        for d in list(g):
            if d*p <= limit:
                g[d*p] = g[d]*local
                factors[d*p] = factors[d]*eta
    total = sum(g.values())
    values = (sum(factors.values())/total)**2
    assert np.max(np.abs(values[safe]-1)) < 1e-12
    spectrum = np.fft.fft(values)/period
    assert abs(spectrum[0]-1/total) < 1e-12
    cap = np.ones(period)/total
    for p in control_primes:
        h = 2/p if power == 1 else 2*(p-1)/(p*p)
        conductor = np.where(indices % (p**power) == 0, 1,
                             np.where(indices % p == 0, p, p**power))
        cap *= np.where(conductor > 1, 6/((1-h)*conductor), 1)
    assert np.all(np.abs(spectrum) <= cap+1e-10)
    stats["periodic coefficients"] += period
    for width in (8, 16, 64, 256):
        words = values[np.arange(width) % period]
        transform = walsh(words)/width
        factors = np.ones(period)
        for j in range(width.bit_length()-1):
            phase = indices*2**(j+1) % period
            factors *= np.cos((np.pi/2)*np.minimum(phase, period-phase)/period)
        overhead = np.dot(np.abs(spectrum[1:]), factors[1:])
        transform[0] -= 1/total
        assert np.max(np.abs(transform)) <= overhead+1e-10
        stats["Walsh coefficients"] += width
        if width == 8:
            # Verify the mass bound for all projected supports.
            indicator = safe[:width].astype(float)
            transformed = walsh(indicator)/width
            for support in range(1, 1 << width):
                energy = sum(transformed[j]**2 for j in range(width) if support >> j & 1)
                assert energy <= indicator.mean()*(1/total+support.bit_count()*overhead)+1e-10
                stats["projection subsets"] += 1


def crt_controls():
    stats = Counter()
    for primes, power, level in product(((3, 5), (3, 5, 7)), (1, 2), (5, 13, 35)):
        envelope(primes, power, level, stats)
    assert stats["overexcluded higher powers"]
    print("Nonnegative sieve and contraction controls", dict(stats))


def transitions():
    stats = Counter()
    for j in range(2, 9):
        occupied = set()
        for d in range(2**(j-1)+1, 2**j, 2):
            for a in range(1, d):
                if gcd(a, d) != 1:
                    continue
                prefix = (a << (2*j))//d
                assert prefix not in occupied
                occupied.add(prefix)
                for half in divmod(prefix, 1 << j):
                    assert 0 < half < 2**j-1
                stats["two transitions"] += 1
        # At even denominator a shift can lose one or both transitions.
        first, last = divmod(2**(2*j-1), 1 << j)
        stats["even modulus failures"] += first == 0 or last == 0
    print("Reduced rational binary-prefix checks", dict(stats))


def moments():
    """Enumerate the exact joint output law from three to eight tag addresses."""
    stats = Counter()
    field = Field(4)
    tags = [tag(field, v, 6) for v in range(8)]
    signs = sorted({sum(((mask & t).bit_count() % 2) << i for i, t in enumerate(tags))
                    for mask in range(1 << 13)})
    assert len(signs) == 128
    outputs = np.array([[(v >> j & 1)+2*(w >> j & 1) for j in range(8)]
                        for v, w in product(signs, repeat=2)], dtype=np.int64)
    outputs ^= outputs[:, :1].copy()
    for n in (1, 3, 6, 8):
        masks = np.array([[(-1)**((m & i).bit_count()) for i in range(4)]
                          for m in range(4)])
        weights = masks[outputs[:, :n]].sum(axis=1)
        for j, moment in ((2, n), (4, 3*n*n-2*n), (6, 15*n**3-30*n*n+16*n)):
            assert np.all((weights[:, 1:]**j).sum(axis=0) == moment*len(outputs))
            stats["moment identities"] += 3
        for flags in ((1, 0, 0, 0), (0, 1, 1, 0), (1, 1, 1, 0)):
            flags = np.array(flags, dtype=np.int64)
            p = flags.mean()
            coefficients = walsh(flags)/4
            counts = np.stack([flags[outputs[:, :n] ^ x].sum(axis=1) for x in range(4)], axis=1)
            assert np.array_equal((weights*coefficients) @ masks, counts)
            for k in (1, 2):
                chosen = np.argsort(np.abs(weights[:, 1:]*coefficients[1:]), axis=1)[:, -k:]+1
                selected = np.take_along_axis(weights*coefficients, chosen, axis=1)
                estimate = n*p+np.sum(selected[:, :, None]*masks[chosen], axis=1)
                variance = np.mean((estimate-n*p)**2)
                energy = np.sum(np.sort(coefficients[1:]**2)[-k:])
                assert abs(np.mean(np.sum(selected**2, axis=1))-variance) < 1e-10
                assert variance**3 <= energy**2*(15*n**3-30*n*n+16*n)*p*(1-p)+1e-10
                stats["adaptive projections"] += 1
                stats["alias changes"] += np.count_nonzero(np.rint(estimate) % 2 != counts % 2)
                if n*p < .5:
                    assert np.mean(estimate >= .5) <= variance/(.5-n*p)**2+1e-10
                    stats["rounding checks"] += 1
                for support in combinations(range(4), k):
                    choice = np.array([int(i in support) for i in range(4)])
                    part = np.mean(counts*choice, axis=1)
                    centered = counts-n*p
                    bound = np.sqrt(np.mean(centered**2, axis=1)*choice.mean()*(1-choice.mean()))
                    assert np.all(part <= n*p*choice.mean()+bound+1e-10)
                    stats["Cauchy tests"] += 1
    # With a known offset, a sign chosen separately at each word can be constant there.
    desired = [0, 1, 1, 1]
    assert all(desired[x] == int((x & x).bit_count() > 0) for x in range(4))
    assert row_support(desired) == 4
    print("Six-wise adaptive checks", dict(stats))


def row_support(values):
    return np.count_nonzero(walsh(np.array(values, dtype=np.int64)))


def tree_controls():
    stats = Counter()
    # Every depth-two tree over two bits, including constant questions.
    words = [np.array([(bits >> j) & 1 for j in range(4)]) for bits in range(16)]
    factors = [np.abs(walsh(w)).sum()/4 for w in words]
    supports = [row_support(w)-int(any(w)) for w in words]
    for i, j, k in product(range(16), repeat=3):
        paths = [(1-words[i])*(1-words[j]), (1-words[i])*words[j],
                 words[i]*(1-words[k]), words[i]*words[k]]
        mass = sum(np.abs(walsh(a)).sum()/4 for a in paths)
        cap = (1+max(supports[t] for t in (i, j, k))**.5)**2
        assert mass <= cap+1e-10
        assert factors[i]+factors[15-i] <= 1+supports[i]**.5+1e-10
        stats["two-step trees"] += 1
    print("Tree norm checks", dict(stats))


def target():
    rho = arb(".924")
    log2 = arb(2).log()
    assert (arb.pi()/8).cos() < rho
    assert (6/(1-arb(2)/B)).log()/log2 < arb("2.6")
    # All frequency-bin comparisons use the scaled error, relative to 1/G.
    first = INDEX_BITS//8192
    middle = INDEX_BITS//400_000
    last = INDEX_BITS//6_400_000
    assert first >= 10179 and middle >= 208 and last >= 13
    assert rho**(2*first) < arb(2)**-2310
    assert 400_000*(1+rho**middle).log()/log2 < arb(".05")
    assert 2*(1+rho**last).log()/log2 < arb(".886")
    assert 12+28-2310 < -1850
    assert 22+3-4096*Q(896, 1000) < -1850
    assert 22+2-200_000*Q(10, 1000) < -1850
    assert 3*arb(2)**-1850 < arb(2)**-1800
    # The previous compressed ideal-sum bound used one removed factor at q|A.
    basic = arb("9.636613")
    excess = arb(".00003714")/(1-arb(1)/B)+2/(B*(1-arb(2)/B)**2)
    for degree, level in ((1, 1_600_000), (2, 800_000)):
        lower = arb(".3115")*(level-20)*log2
        assert ((1+arb(2).sqrt()).log()/arb(2).sqrt()-2/arb(2)**20)/2 > arb(".3115")
        value = basic*(excess.exp() if degree == 2 else 1)/lower
        assert value < degree*arb(".00002795")
        print("Conductor power, 1/G ceiling", degree, value.str(14))
    assert (1+arb(2)**(arb(67)/2))**23 < arb(2)**771
    assert (1+arb(2)**(arb(157)/2))**23 < arb(2)**1806
    max_overhead = (1+arb(2)**(arb(157)/2))**23*arb(2)**-1800
    print("Worst 157-bit support selector cap", (arb(".00002795")*(1+max_overhead)).str(14))
    n = 1_951_424
    high = arb("1.300387")/W
    low = arb("1.10")/W
    residual = (arb("2.21e-22")+arb("6.47e-27"))/W
    assert residual < arb(2)**-94
    epsilon = ((arb(".0000559")*(1+arb(2)**-1733)).sqrt()+(residual/low).sqrt())**2
    assert epsilon < arb(".000056")
    capture = (arb(15)*epsilon**2).root(3)
    variance = n*high*capture
    # The odd probability is a lower bound for the actual ordinary flags themselves.
    odd = (1-binomial(n, Q("1.10")/W, 6))/2
    probability = arb(odd.numerator)/odd.denominator
    distance = arb(".5")-n*high
    rounding_loss = probability-variance/(distance**2+variance)
    signed_loss = probability-variance/distance**2
    optimal_loss = probability-((4*distance**2+4*variance).sqrt()-2*distance)/2
    print("Projected energy ratio, mean and variance caps", epsilon.str(12), (n*high).str(12),
          variance.str(12))
    print("Odd floor, clipped, signed and sparse Boolean error floors",
          probability.str(13), rounding_loss.str(13), signed_loss.str(13), optimal_loss.str(13))
    assert rounding_loss > signed_loss > arb(".17") and optimal_loss > arb(".19")
    for rank in (65, 63, 42):
        days = arb(2)**rank/(8*arb(320)*10**9*86400)
        print("Tag bits, full and third-of-table transfer days", rank, days.str(10), (days/3).str(10))


if __name__ == "__main__":
    ctx.threads = 1
    with ctx.workprec(100):
        target()
    crt_controls()
    transitions()
    moments()
    tree_controls()
