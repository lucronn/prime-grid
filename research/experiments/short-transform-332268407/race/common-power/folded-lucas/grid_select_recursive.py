"""Conditional sampling of squarefree Fourier groups by rounded logarithmic cost."""
from bisect import bisect_right
from itertools import product
from math import comb, factorial, prod, sqrt
from random import Random
from time import process_time

import numpy as np
from flint import arb, ctx

from grid_flat_transfer import mertens
from grid_select_fourier import coefficients, reduced_grid
from grid_strip_holdout import small_primes


def factors(bound, step, resolution):
    return [(p, p-1 if p <= 31 else p, (p**resolution).bit_length())
            for p in small_primes(bound) if step % p]


def shifted(poly, a, b, delta):
    """Multiply by a + b z^delta, truncating at input degree."""
    out = [a*x for x in poly]
    for i in range(delta, len(poly)):
        out[i] += b*poly[i-delta]
    return out


def suffix_norms(terms, cap):
    suffix = [[1]+[0]*cap]
    for p, h, cost in reversed(terms):
        suffix.append(shifted(suffix[-1], h*h, p-1, cost))
    return suffix[::-1]


def mass(prefix, suffix):
    total = value = 0
    for coef, weight in zip(prefix, reversed(suffix)):
        total += coef
        if weight:
            value += weight*total**2
    return value


def prefix_amplitude(terms, bits, cap):
    prefix = [1]+[0]*cap
    for (p, h, cost), bit in zip(terms, bits, strict=True):
        prefix = shifted(prefix, h, 1-p*bit, cost)
    return prefix


def draw_mask(rng, terms, suffix):
    prefix = [1]+[0]*(len(suffix[0])-1)
    prob_mass = sum(suffix[0])
    mask = []
    for i, (p, h, cost) in enumerate(terms):
        hit = shifted(prefix, h, 1-p, cost)
        hit_mass = mass(hit, suffix[i+1])
        total = p*prob_mass
        assert 0 <= hit_mass <= total
        if rng.randrange(total) < hit_mass:
            prefix = hit
            prob_mass = hit_mass
            mask.append(True)
        else:
            prefix = shifted(prefix, h, 1, cost)
            prob_mass, residue = divmod(total-hit_mass, p-1)
            assert residue == 0
            mask.append(False)
    assert prob_mass == sum(prefix)**2 > 0
    return tuple(mask)


def lift(rng, terms, bits, first, step, count):
    k, modulus = 0, 1
    for (p, _, _), hit in zip(terms, bits, strict=True):
        residue = 0 if hit else rng.randrange(1, p)
        k += modulus*((residue-first-step*k)*pow(step*modulus, -1, p) % p)
        modulus *= p
    k += modulus*rng.randrange((count+modulus-1)//modulus)
    return k


def linear_tail(terms, split, bits, cap, largest):
    """An affine remaining wave when each pair of tail costs exceeds cap."""
    left, right = terms[:split], terms[split:]
    assert 2*min(cost for _, _, cost in right) > cap
    prefix = prefix_amplitude(left, bits, cap)
    common = prod(h for _, h, _ in right)
    base = common*sum(prefix)
    changes = {}
    for p, h, cost in right:
        term = common//h*sum(prefix[:cap-cost+1])
        base += term
        changes[p] = -p*term
    # At most k tail hits are possible given n <= largest.
    divisor = prod(term[0] for term, hit in zip(left, bits) if hit)
    k = 0
    for p in changes:
        divisor *= p
        if divisor > largest:
            break
        k += 1
    down = sum(sorted(x for x in changes.values() if x < 0)[:k])
    up = sum(sorted((x for x in changes.values() if x > 0), reverse=True)[:k])
    bound = max(abs(base+down), abs(base+up))**2
    return base, changes, bound


def tiny():
    labels, step, primes = reduced_grid()
    first, count = int(labels[0]), len(labels)
    cap = 96
    terms = factors(63, step, 16)
    pairs, _, direct, _, _ = coefficients(6, step, labels)
    split = 5
    wheel = prod(p for p, _, _ in terms[:split])
    assert wheel <= count
    suffix = suffix_norms(terms, cap)
    z = sum(suffix[0])
    masks, cdf, total = [], [], 0
    amplitude = []
    for bits in product((False, True), repeat=split):
        base, changes, bound = linear_tail(terms, split, bits, cap, int(labels[-1]))
        prefix = prefix_amplitude(terms[:split], bits, cap)
        v = mass(prefix, suffix[split])
        for i in range(split):
            cut = prefix_amplitude(terms[:i], bits[:i], cap)
            p, h, cost = terms[i]
            hit = mass(shifted(cut, h, 1-p, cost), suffix[i+1])
            miss = mass(shifted(cut, h, 1, cost), suffix[i+1])
            assert hit+(p-1)*miss == p*mass(cut, suffix[i])
        multiplicity = prod(p-1 for (p, _, _), hit in zip(terms, bits) if not hit)
        total += v*multiplicity
        masks.append((bits, base, changes, bound))
        cdf.append((cdf[-1] if cdf else 0)+bound*multiplicity)
    assert total == wheel*z
    by_bits = {entry[0]: entry for entry in masks}
    for n in labels.tolist():
        bits = tuple(n % p == 0 for p, _, _ in terms[:split])
        _, base, changes, bound = by_bits[bits]
        a = base+sum(v for p, v in changes.items() if n % p == 0)
        assert a*a <= bound
        amplitude.append(a)
    assert np.max(np.abs(np.array([a/sqrt(z) for a in amplitude])-direct)) < 1e-11
    mass_all = sum(a*a for a in amplitude)
    mass_prime = sum(a*a for a, prime in zip(amplitude, primes) if prime)
    acceptance = mass_all/(cdf[-1]*((count+wheel-1)//wheel))
    print("Grid terms, tags, wheel, prefix masks", len(terms), len(pairs), wheel, len(masks))
    print("Prime given ideal wave, hybrid acceptance", mass_prime/mass_all, acceptance)
    rng = Random(65191)
    trials = hits = 0
    kept = 16_384
    for _ in range(kept):
        while True:
            trials += 1
            pos = bisect_right(cdf, rng.randrange(cdf[-1]))
            bits, base, changes, bound = masks[pos]
            k = lift(rng, terms[:split], bits, first, step, count)
            if k >= count:
                continue
            n = first+step*k
            a = base+sum(v for p, v in changes.items() if n % p == 0)
            assert a == amplitude[k]
            if rng.randrange(bound) < a*a:
                hits += int(primes[k])
                break
    print("Hybrid attempts, returns, prime, observed rate", trials, kept, hits, hits/kept)
    assert abs(hits/kept-mass_prime/mass_all) < 0.02
    assert abs(kept/trials/acceptance-1) < 0.05


def wide():
    rng = Random(887)
    q = (1 << 521)-1
    step = 2*q
    x = 1 << 1536
    first = 1+step*(x//step+1)
    count = 1 << (((2*x-first)//step+1).bit_length()-1)
    assert x < first < first+step*(count-1) <= 2*x < q**3
    terms = factors(700, step, 1)
    cap = 288
    wheel = prod(p for p, _, _ in terms)
    assert wheel*(1 << 32) < count
    suffix = suffix_norms(terms, cap)
    counts = [1]+[0]*cap
    tags = counts.copy()
    for p, _, cost in terms:
        counts = shifted(counts, 1, 1, cost)
        tags = shifted(tags, 1, p-1, cost)
    peak = sum(prefix_amplitude(terms, [False]*len(terms), cap))**2
    print("Wide terms, wheel bits, block bits, degree", len(terms), wheel.bit_length(),
          count.bit_length()-1, cap)
    print("Groups, frequency bits, gain on wheel", sum(counts), sum(tags).bit_length(),
          peak/sum(suffix[0]))
    for _ in range(4):
        bits = draw_mask(rng, terms, suffix)
        k = lift(rng, terms, bits, first, step, count)
        assert k < count
        n = first+step*k
        assert tuple(n % p == 0 for p, _, _ in terms) == bits
    print("Four complete conditional draws, divisibility bits verified")


def limits():
    """A layered lower sieve for every permitted set of prime coordinates."""
    two = arb(2)
    ln2 = two.log()
    nbits = 332_192_810
    raw = 2*(1+two**-48)*(1+two**-492)/(nbits*ln2)
    for width, top, budget in ((32_292_712, 35, 29), (32_292_712, 90, 84),
                               (32_292_712, 1_510_000, 1_509_980),
                               (221_243_944, 9_009_472, 9_009_449)):
        assert two**(top-budget) > (1+two**-20)*top*ln2
        cuts = [top]
        while cuts[-1] > 256:
            cuts.append((cuts[-1]+3)//4)
        cost = 16*sum(cuts[:-1])+128*cuts[-1]
        assert width-cost > 2000
        error = arb(0)
        for high, low in zip(cuts, cuts[1:]):
            ratio = mertens(high*ln2, 1)/mertens(low*ln2, -1)
            assert ratio.log() < arb("1.39") and ratio < arb("4.001")
            error += arb("4.001")*arb("1.39")**16/factorial(16)
        last = mertens(cuts[-1]*ln2, 1)/2
        assert last.log() < 6
        error += 6**128*last/factorial(128)
        hi = mertens(top*ln2, 1)
        error += (len(cuts)+1)*two**(cost-width)*hi/2
        assert error < two**-31
        surv = 2*(1-two**-31)/hi
        rate = raw/surv
        projected = (((1+two**-52)*rate.sqrt()+two**-52)**2)/(1-two**-132)
        overall = 1-(1-two**-38)**14*(1-projected)**14
        assert overall < arb("0.5")
        print("Block bits, prime budget exponent, cutoff bits, expansion bits, rate, 14 draws",
              width, budget, top, cost, rate, overall)
    # Verify the combined pointwise polynomial on all hit counts up to 7
    # for reduced layers and cut orders.
    for counts in product(range(8), repeat=3):
        orders = (2, 4, 6)
        upper = [sum((-1)**k*comb(t, k) for k in range(order+1))
                 for t, order in zip(counts, orders)]
        lower = prod(upper)-sum(comb(t, order)*prod(upper[:i]+upper[i+1:])
                               for i, (t, order) in enumerate(zip(counts, orders)))
        assert lower <= int(not any(counts)) <= prod(upper)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 180
    started = process_time()
    tiny()
    wide()
    limits()
    print("CPU seconds", process_time()-started)
