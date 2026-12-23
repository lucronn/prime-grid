"""Shallow survival check and sign-only projection for the four-prime strip."""

from bisect import bisect_right
from collections import Counter
from itertools import accumulate, product
from math import ceil, gcd, log, prod
from random import Random

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import is_prime, jacobi

from gfn_discovery_smooth_twist import HEIGHT, K, LOW
from gfn_discovery_thirteen_grid import ODD, axes, mask_digest, populations, screen
from gfn_discovery_thirteen_neighbors import START, STOP, direct
from structure import progression_primes

STEP = 1 << (K+1)
FIRST_BAND = STOP.bit_length()-1
STOP_BAND = 59
DRAWS = 1 << 22
JOBS = 1_667_243
SEED = 20261221990


def classes(coarse, fine, selected):
    """Count (gcd, primitive parity mask) without storing candidate exponents."""
    offsets = np.asarray([row for _, row in fine], dtype=np.int16).T
    counts = Counter()
    for (_, digits), eligible in zip(coarse, selected, strict=True):
        exponents = offsets[:, eligible]+np.array(digits, dtype=np.int16)[:, None]
        g = np.gcd.reduce(exponents)
        assert np.all((g > 0) & (g & (g-1) == 0))
        a, b, c = (exponents[1:]//g) & 1
        codes = 8*g+a+2*b+4*c
        counts.update({divmod(j, 8): int(n) for j, n in enumerate(np.bincount(codes)) if n})
    assert counts.total() == int(selected.sum())
    return counts


def census():
    coarse, fine, denom = axes((13, 9, 11))
    witnesses, primitive = populations(coarse, fine, denom)
    early = screen(coarse, fine, denom, bits=28)
    early &= witnesses > 0
    before = classes(coarse, fine, early)
    live = screen(coarse, fine, denom)
    live &= witnesses > 0
    assert not (live & ~early).any()
    assert mask_digest(live) == "28528633d9ca3ea548092f02307450594aeed40d0723d99c74e4203f55ce1768"
    counts = classes(coarse, fine, live)
    assert counts.total() == 5_006_526
    assert sum(n for (g, _), n in counts.items() if g == 1) == int((live & primitive).sum())
    print("32-bit counts by gcd and mask", sorted(counts.items()))
    return before, counts


def signs(q):
    # Since q = 1 mod 8, the sign at 2 is positive. Use reciprocity at 3, 5, 7.
    return sum((1 << i) for i, p in enumerate(ODD) if jacobi(q, p) == -1)


def match(s, mask, n):
    return ((s & mask).bit_count()-n) % 2 == 0


def hazards(counts, lower, upper):
    """Exact progression membership. Use only quadratic signs of the support primes."""
    costs = Counter()
    groups = sorted({g for g, _ in counts})
    tested = 0
    for q in progression_primes(STEP, STEP*upper-1):
        k = (q-1)//STEP
        if k < lower:
            continue
        tested += 1
        s = signs(q)
        if tested <= 64:
            for mask in range(8):
                odd = prod(p for i, p in enumerate(ODD) if (mask >> i) & 1)
                direct = pow(odd, (q-1)//2, q)
                assert direct == (-1 if (mask & s).bit_count() % 2 else 1) % q
        for g in groups:
            if k % g:
                break
            n = k//g
            assert n > 1
            costs[g, s, n % 2] += (arb(n)/(n-1)).log()
    print("k interval and progression primes", lower, upper, tested)
    return {(g, mask): sum(costs[g, s, (s & mask).bit_count() % 2] for s in range(8))
            for g, mask in counts}


def backtest(early, late):
    logs = hazards(early, 256, START)
    predicted = Counter()
    actual = Counter()
    for key, n in early.items():
        g, _ = key
        predicted[g] += n*(-logs[key]).exp()
        actual[g] += late[key]
    assert actual.total() == late.total()
    print("28-to-32 expected, actual, relative error")
    for g in sorted(predicted):
        print(g, round(float(predicted[g]), 3), actual[g], float(actual[g]/predicted[g]-1))
    print("Pooled", float(predicted.total()), late.total(), float(late.total()/predicted.total()-1))


def sample(counts):
    """Uniform class by multiplicity, then a harmonic proposal on n=k/g."""
    keys = sorted(counts)
    ends = list(accumulate(counts[key] for key in keys))
    rng = Random(SEED)
    prime = hits = 0
    for _ in range(DRAWS):
        g, mask = keys[bisect_right(ends, rng.randrange(ends[-1]))]
        first = (1 << rng.randrange(FIRST_BAND, STOP_BAND))//g
        n = rng.randrange(first, 2*first)
        if rng.randrange(n) >= first:
            continue
        q = STEP*g*n+1
        if not is_prime(q):
            continue
        prime += 1
        passed = match(signs(q), mask, n)
        if prime <= 64:
            assert fmpz(q).is_prime()
            odd = prod(p for i, p in enumerate(ODD) if (mask >> i) & 1)
            assert passed == (pow(odd, (q-1)//2, q) == (-1)**(n % 2) % q)
        hits += passed
    upper = hits+1
    while upper-hits-hits*log(upper/hits) < 27:
        upper += 1
    for t in (upper-1, upper):
        assert (t-hits-hits*(arb(t)/hits).log() >= 27) == (t == upper)
    minimum = (1 << FIRST_BAND)//max(g for g, _ in counts)
    print("Draws, probable primes, matches, upper, least n", DRAWS, prime, hits, upper, minimum)
    return arb((STOP_BAND-FIRST_BAND)*upper*minimum)/(DRAWS*(minimum-1))


def variance(levels):
    """Count pairs with a possible common primitive direction modulo each divisor."""
    assert HEIGHT < 2*LOW and HEIGHT-LOW < 2 << K
    ceiling = arb(HEIGHT)/(1 << K)
    weights = [arb(p).log()/arb(2).log() for p in ODD]
    width = sum(weights)
    volume = 6*prod(weights)
    maximum = int((ceiling**2/weights[0]).sqrt().floor().unique_fmpz())
    phi = [sum(gcd(t, d) == 1 for t in range(d)) for d in range(maximum+1)]
    caps = {}
    for b, population in levels.items():
        for d in range(2, maximum+1):
            side = (ceiling/b-1-width)/d+width
            caps[b, d] = min(population, phi[d]*side**3/volume)
    pairs = arb(0)
    for g, b in product(levels, repeat=2):
        limit = int((ceiling**2/(g*b*weights[0])).sqrt().floor().unique_fmpz())
        mass = levels[g]*levels[b]
        for d in range(2, limit+1):
            near = min(levels[g]*caps[b, d], levels[b]*caps[g, d])
            mass += (1+arb(phi[d])/d)*near
        pairs += min(g, b)*mass
    result = arb(levels.total())/4+arb.pi()**2*pairs/(6*START)
    print("Maximum small divisor, variance cap, SD cap", maximum, result, result.sqrt())
    return result


def shortage(mean, bound, population):
    for retention in (arb(1), arb(9)/10):
        mu = retention*mean
        excess = mu-JOBS
        var = retention**2*bound+retention*(1-retention)*population
        if excess > 0:
            risk = var/(var+excess**2)
            missing = ((var+excess**2).sqrt()-excess)/2
            print("Retention, mean floor, risk cap, expected missing cap, passes",
                  float(retention), int(mu.floor().unique_fmpz()), float(risk),
                  ceil(float(missing)), bool(20*risk < 1))
        else:
            print("Insufficient conditional reserve", mu, JOBS)


def report():
    before, counts = census()
    backtest(before, counts)
    assert STOP == 1 << FIRST_BAND
    logs = hazards(counts, START, STOP)
    early = sum(n*logs[key] for key, n in counts.items())/counts.total()
    late = sample(counts)
    mean = counts.total()*(-(early+late)).exp()
    print("Average log costs 32–38, 38–79, conservative conditional mean", early, late, mean)
    levels = Counter()
    for (g, _), n in counts.items():
        levels[g] += n
    print("Group totals", sorted(levels.items()))
    shortage(mean, variance(levels), counts.total())
    shortage(mean, direct(levels), counts.total())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable survival model checks")
    with ctx.workprec(128):
        report()
