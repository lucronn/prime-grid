"""Price a free joint character gate with any chosen smoothness threshold."""

from collections import Counter
from decimal import Decimal as D
from fractions import Fraction
from hashlib import sha256
from math import gcd, isqrt, prod
from random import Random
from struct import pack

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import is_prime

from gfn_gaussian_check import HIGH, M
from gfn_gaussian_pivots import JOBS, generators, product_prices
from gfn_gaussian_sparse import (COUNTS, INTERCEPT, N, SLOPE, census,
                                 multiplicities, raw_inventory)
from gfn_gaussian_sweep import LIMIT

CUTOFFS = (2,3,5,7,11,13,17,23,31,47,61,97,127,251,509,1021,4093,65521)
DRAWS = 4096
MIN_PRIMES = 4_381_931_139_295_672
MAX_ORDER = 512
MIN_STRATUM = 2**38
PHI = (0,1,1,2,2,4,2,6)
LEVELS = (49, 9)


def verify_probabilities():
    with ctx.workprec(128):
        count = arb(".00760143881745")*2**59
        assert count > MIN_PRIMES
        log_bound = (arb(len(CUTOFFS)*N*(MAX_ORDER//4)).log()+5101*arb(2).log()
                     -arb(MIN_STRATUM)/(2*200**2*MAX_ORDER))
        assert log_bound < -3000
        risk = (arb(-2*DRAWS)/625).exp()*len(CUTOFFS)*len(LEVELS)
        assert risk < arb(".0001")
        print("Group log risk, simultaneous mean risk", float(log_bound), float(risk))


def controls():
    checked = 0
    for g in range(4, MAX_ORDER+1, 4):
        for delta in range(8):
            common = gcd(g, delta)
            expected = 1+sum(PHI[t] for t in range(2, 8) if g%t == 0 and delta%t == 0)
            if delta == 0:
                expected += sum(int(fmpz(t).euler_phi()) for t in range(8, g+1) if g%t == 0)
            assert common == expected
            if g <= 32:
                for shift in range(g):
                    actual = sum((a*delta+shift)%g == 0 for a in range(g))
                    assert actual == (common if shift%common == 0 else 0)
                    checked += 1
    # Actual unit powers at small q. Requiring the largest smooth divisor
    # agrees with the simultaneous requirements for all available divisors.
    events = 0
    for q in (97, 193, 257, 769):
        root = next(j for j in range(1, q) if j*j % q == q-1)
        for m in (8, 16):
            if (q-1)%(4*m):
                continue
            u = (q-1)//m
            for bound in (2, 3, 5):
                g = prod(int(p)**e for p,e in fmpz(u).factor() if p <= bound)
                divisors = [t for t in range(1, g) if g%t == 0]
                prime_powers = [int(p)**e for p,e in fmpz(g).factor()]
                for z in range(1, q):
                    for target in (root, q-root):
                        def passes(t):
                            return pow(z, (q-1)//t, q) == pow(target, u//t, q)
                        assert passes(g) == all(passes(t) for t in prime_powers)
                        if passes(g):
                            assert all(passes(t) for t in divisors)
                        if pow(z, m, q) == target:
                            assert passes(g)
                        events += 1
    print("GCD checks, shifted laws and scalar comparisons", 8*MAX_ORDER//4, checked, events)


def sample(draws=DRAWS, seed=20261221595):
    rng = Random(seed)
    trials = 0
    indices = []
    while len(indices) < draws:
        k = rng.randrange(4096, 5 << 57)
        trials += 1
        q = 1+4*M*k
        if is_prime(q):
            assert fmpz(q).is_prime()
            indices.append(k)
    digest = sha256(b"".join(pack("<Q", k) for k in indices))
    print("Uniform trials, accepted, distinct, SHA", trials, len(indices), len(set(indices)), digest.hexdigest())
    return indices


def spectra(indices, max_order=MAX_ORDER):
    primes = [int(p) for p in range(2, CUTOFFS[-1]+1) if fmpz(p).is_prime()]
    groups = []
    prev = 1
    for bound in CUTOFFS:
        groups.append(prod(p for p in primes if prev < p <= bound))
        prev = bound
    counts = [Counter() for _ in CUTOFFS]
    for j, k in enumerate(indices):
        rem = 4*k
        for t, block in enumerate(groups):
            if (4*k)//rem <= max_order:
                factor = gcd(rem, block)
                while factor > 1:
                    rem //= factor
                    factor = gcd(rem, block)
            g = min(max_order+1, (4*k)//rem)
            counts[t][g] += 1
            if j < 64:
                other = 4*k
                for p in primes:
                    if p > CUTOFFS[t]:
                        break
                    while other%p == 0:
                        other //= p
                assert g == min(max_order+1, (4*k)//other)
    return counts


def penalties(g, limits):
    # There are no distinct coincident odd signatures modulo t>=8.
    result = np.full(LIMIT+1, g-1, dtype=np.int64)
    for t in range(2, 8):
        if g%t == 0:
            result += PHI[t]*(limits[t-1]-1)
    return result


def costs(norms, rows, limits):
    split = np.array([isqrt(int(p))**2 != p for p in norms])
    x = rows[split]
    variance = Fraction(int(x.sum()), 4)+Fraction(23*45**2*int(x @ (x-1)), 10**9)
    free = int(COUNTS[2]-rows.sum())
    assert free == 266237
    means = np.where(split, 45, 100)*rows
    max_cofactor = HIGH//norms
    tail = HIGH//(LIMIT+1)
    prices = {risk: {MAX_ORDER+1: 0} for risk in LEVELS}
    for g in range(4, MAX_ORDER+1, 4):
        penalty = penalties(g, limits)
        scores = means+100*penalty[max_cofactor]
        ranked = np.maximum(scores, 100*(limits[0][tail]+penalty[tail]))
        prefix = np.cumsum(np.sort(ranked)[::-1])

        def clears(d, risk):
            gap = 100*(JOBS-free)-int(prefix[d-1])
            return gap > 0 and variance*d*10**6 < risk*gap**2

        for risk in LEVELS:
            lo, hi = 1, len(norms)
            while hi-lo > 1:
                mid = (lo+hi)//2
                if clears(mid, risk):
                    lo = mid
                else:
                    hi = mid
            assert clears(lo, risk) and not clears(hi, risk)
            rank = lo*Fraction(199, 200)
            value = max(16*rank, SLOPE*rank-INTERCEPT)
            prices[risk][g] = int(value)
            assert prices[risk][g] <= prices[risk][4]
            if g in (4, 8, 12, 16, 32, 64, 128, 256, 512):
                print("Order, risk %, max weight excluded, floor", g, risk, lo, int(value))
    return prices


def evaluate(prices, counts):
    rare = Fraction((MAX_ORDER//4)*MIN_STRATUM, MIN_PRIMES)
    print("Rare stratum debit", float(rare))
    for risk in LEVELS:
        price = prices[risk]
        for bound, hist in zip(CUTOFFS, counts, strict=True):
            assert sum(hist.values()) == DRAWS
            estimate = Fraction(sum(n*price[g] for g, n in hist.items()), DRAWS)
            lower = max(0, int(estimate-price[4]*(Fraction(1, 25)+rare)))
            print("Risk %, B, skipped, sampled, floor, excludes earlier and slower", risk, bound,
                  hist[MAX_ORDER+1], round(float(estimate), 3), lower, lower > 17689, lower > 15827)
            if risk == 49 and bound in (2, 7, 31, 127, 1021):
                product_prices(D(lower))


def main():
    verify_probabilities()
    controls()
    counts = spectra(sample())
    print("Dyadic histogram", sorted(counts[0].items()))
    limits = multiplicities(range(1, 8))
    norms = np.array([n for n in generators(LIMIT) if n > 449], dtype=np.int64)
    rows = census(norms, raw_inventory(norms))
    prices = costs(norms, rows[:, 2], limits)
    evaluate(prices, counts)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable tag checks")
    main()
