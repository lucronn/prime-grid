"""Small ordinary modular coefficient comparisons and a shared prime fingerprint."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import ceil, expm1, isqrt, log, log1p, prod
from random import Random

import numpy as np

from bank_prefix import supply
from binary_rank import timed
from binomial_bounds import RATE
from character import jacobi
from cubic_short import strong_filter
from cubic_sign_price import PROOF
from cycle_bit import SQUARE_SECONDS
from dyadic import N_BITS
from inert_cube import POPULATION, inert_pool
from primitive import divisors
from probe import HI, YEAR
from signed_root import factors, run_controls
from structure import primes_through
from ternary_count import quotient


LENGTH = N_BITS+28
BAND = 63
ATTEMPTS = 4096


def shift_sum(series, terms):
    result = np.zeros_like(series)
    for offset, sign in terms:
        result[offset:] += sign*series[:len(series)-offset]
    return result


def euler_sixteen(limit):
    # E^16 = E(q) E(q^3)^2 E(q^9) in characteristic three.
    series = np.zeros(limit+1, dtype=np.int64)
    series[0] = 1
    for scale in (1, 3, 3, 9):
        terms = [(0, 1)]
        j = 1
        while scale*j*(3*j-1) <= 2*limit:
            for side in (-1, 1):
                index = scale*j*(3*j+side)//2
                if index <= limit:
                    terms.append((index, (-1)**j))
            j += 1
        series = shift_sum(series, terms) % 3
    return series


def coefficients(ds, a):
    signs = [jacobi(a, d) for d in ds]
    return sum(signs), sum(quotient(d)*s for d, s in zip(ds, signs)) % 3


def positive_signs(parts, stats):
    even = [e for p, e in parts if e % 2 == 0]
    odd = [e for p, e in parts if e % 2]
    passed = total = 0
    for signs in product((-1, 1), repeat=len(parts)):
        if prod(s**e for s, (_, e) in zip(signs, parts)) != 1:
            continue
        total += 1
        value = prod(sum(s**j for j in range(e+1)) for s, (_, e) in zip(signs, parts))
        if value % 2**25 != 2:
            continue
        passed += 1
        assert len(odd) == 1 and odd[0] % 4 == 1
        if even:
            step = min(f & -f for f in even)
            count = sum(s == 1 and f % (2*step) == step for s, (_, f) in zip(signs, parts))
            assert ((odd[0]+1)//2*(1+step*count)-1) % (2*step) == 0
    stats["sign rows"] += total
    if len(parts) > 1:
        assert 2*passed <= total
        stats["mixed with a pass"] += bool(passed)


def twists():
    limit = 32767
    series = euler_sixteen((limit-2)//3)
    stats = Counter()
    first = {}
    bank = primes_through(89)[1:]
    for n in range(7, limit+1, 8):
        if n % 9 not in (2, 5):
            continue
        parts = factors(n)
        ds = divisors(n)
        prime = len(ds) == 2
        d, c = coefficients(ds, -3)
        assert d == 0 and c == 2*series[(n-2)//3] % 3
        passes = (c+quotient(n)) % 3 == 0
        assert passes or not prime
        label = "prime" if prime else "repeated" if any(e > 1 for p, e in parts) else "squarefree"
        stats[label] += 1
        stats[label+" pass"] += passes
        if passes and not prime:
            first.setdefault(label, (n, parts))
        a = next(-p for p in bank if jacobi(-p, n) == 1)
        d, c = coefficients(ds, a)
        assert (2*c-quotient(n)*d) % 3 == 0
        assert (c == quotient(n)) == (d % 3 == 2)
        positive_signs(parts, stats)
    print("twist grid", dict(stats), "first false passes", first)


def triangular_series(limit):
    """σ₁(8j+7)/8 from three triangular indices and one fourfold index."""
    series = np.zeros(limit+1, dtype=np.int64)
    series[0] = 1
    assert (isqrt(2*limit)+1)**4 < 2**63
    for scale in (1, 1, 1, 4):
        terms = [(scale*i*(i+1)//2, 1) for i in range(isqrt(2*limit//scale)+1)
                 if scale*i*(i+1)//2 <= limit]
        series = shift_sum(series, terms)
    return series


def sigma_grid(maximum):
    series = triangular_series(maximum//8)
    counts = Counter()
    first = {}
    for n in range(7, maximum+1, 8):
        parts = factors(n)
        sigma = prod((p**(e+1)-1)//(p-1) for p, e in parts)
        assert sigma == sum(divisors(n)) == 8*int(series[n//8])
        gap = sigma-n-1
        prime = parts == [(n, 1)]
        assert gap >= 0 and (gap == 0) == prime
        counts["total"] += 1
        counts["prime"] += prime
        if prime:
            continue
        counts["repeated"] += any(e > 1 for p, e in parts)
        for ell in (3, 5, 17, 257):
            if gap % ell == 0:
                counts[ell] += 1
                first.setdefault(ell, n)
    print("sigma grid and composite collisions", dict(counts), "first", first)


def sample(counts):
    rng = Random(20261217)
    for _ in range(ATTEMPTS):
        counts["proposals"] += 1
        ell = (1 << BAND)+2*rng.getrandbits(BAND-1)+1
        if strong_filter(ell, rng, counts):
            return ell
    raise ArithmeticError("diagnostic sampling failed")


def controls():
    times = Counter()
    counts = Counter()
    with timed(times, "pool"):
        cases = inert_pool()
    with timed(times, "extra"):
        trial = primes_through(997)
    with timed(times, "prime"):
        ell = sample(counts)
    with timed(times, "prefix"):
        series = triangular_series(max(cases)//8)
    print("sampler", ell, dict(counts), "setup ms", {k: 1000*t for k, t in times.items()})
    run_controls(cases, "uniform", lambda n, c: True, times["pool"])
    run_controls(cases, "TF997", lambda n, c: all(n == p or n % p for p in trial),
                 times["pool"]+times["extra"])
    run_controls(cases, "fixed C", lambda n, c: (coefficients(divisors(n), -3)[1]+quotient(n)) % 3 == 0,
                 times["pool"])
    setup = times["pool"]+times["prime"]
    run_controls(cases, "sigma scan", lambda n, c: (sum(divisors(n))-n-1) % ell == 0, setup)
    run_controls(cases, "shared theta", lambda n, c: (int(series[n//8])-n//8-1) % ell == 0,
                 setup+times["prefix"])


def price():
    # A positive gap < N/16 for all composite TF28 positions, by Bernoulli.
    assert 17*(LENGTH//28) < 2**28
    count = (LENGTH-5)//BAND
    band_min = Fraction(2**BAND, 1)/HI*(Fraction(2, BAND+1)-Fraction(125506, 100000*BAND))
    assert band_min >= Fraction(2**BAND, BAND)
    collision = POPULATION*count/band_min
    assert collision < Fraction(1, 1000)
    # Rejection from odd words. Exhaustion <= exp(-2*ATTEMPTS/BAND).
    assert Fraction(2*ATTEMPTS, BAND) > 128*HI
    error = Fraction(1, 2**128)+Fraction(ATTEMPTS, 4**64)
    risk = collision+error
    chance = supply(POPULATION)-risk
    assert chance > Fraction(1, 2)
    print("gap factor cap, union, sampler risk, conditional lower", count, float(collision),
          float(error), float(chance))
    for width in (0, .25, .5, 1):
        mixture = sum(-expm1(POPULATION*log1p(-float(RATE)*(1+sign*width)))
                      for sign in (-1, 1))/2
        print("rate half-width, chance after risk", width, mixture-float(risk))
    trials = ceil(log(.5)/log1p(-float(RATE)))
    assert trials <= POPULATION
    for ratio in (1, 2, 3):
        room = (YEAR-76)*86400-2*ratio*PROOF-POPULATION*Fraction(1, 1000)
        print("ratio, proof days, direct years, s/coefficient, scalar slots", ratio,
              float(ratio*PROOF/86400), float((trials+1)*ratio*PROOF/(YEAR*86400)),
              float(room/POPULATION), int(room/(POPULATION*ratio*SQUARE_SECONDS)))


if __name__ == "__main__":
    twists()
    sigma_grid(max(inert_pool()))
    controls()
    price()

