"""Simultaneous doubled-GFN price-prefix supply conditional on known Legendre signs."""

from decimal import Decimal as D, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import gcd
from random import Random

import gmpy2 as mp
import numpy as np
from flint import fmpz

import gfn_doubled_order as grid
import gfn_survival_product as units


DRAWS = 262144
TARGET = D(".520")
CHUNK = 128


def parity_controls():
    laws = impossible = 0
    for k, d in product(range(2, 11), (1, 2, 3, 6, 7, 14)):
        for a, b, shift in product(range(2), range(2), (0, 2, 4)):
            left = right = both = 0
            for x, y in product(range(a, 2*k, 2), range(b, 2*k, 2)):
                u = x == k
                v = (x+d*y+shift) % (2*k) == k
                left += u
                right += v
                both += u and v
            assert left == k*(a == k % 2)
            assert right == k*((a+d*b) % 2 == k % 2)
            assert both in (0, gcd(k, d))
            if not left or not right:
                assert not both
                impossible += 1
            laws += 1
    print("Parity laws and impossible joint targets", laws, impossible)


def physical(values, primes):
    hits = matches = 0
    for q in primes[:64]:
        k = q >> 24
        for raw in values[::len(values)//256][:256]:
            d = int(raw)
            sign = int(mp.jacobi(d, q))
            odd = d//(d & -d)
            assert sign == mp.jacobi(q, odd)
            match = sign == 1-2*(k % 2)
            matches += match
            if pow(d << grid.SHIFT, grid.L, q) == q-1:
                assert match
                hits += 1
    assert 0 < hits < matches < 64*256
    print("Physical pairs, sign matches and actual strikes", 64*256, matches, hits)


def harmonic():
    rng = Random(20261221488)
    accepted = []
    kept = 0
    for _ in range(DRAWS):
        start = 1 << rng.randrange(8, 55)
        k = rng.randrange(start, 2*start)
        if rng.randrange(k) >= start:
            continue
        kept += 1
        q = (k << 24)+1
        if mp.powmod(2, k << 23, q) == 1 and fmpz(q).is_prime():
            accepted.append(k)
    _, upper = units.interval(len(accepted), DRAWS)
    mass = 47*upper
    print("Draws, kept, prime events, k digest", DRAWS, kept, len(accepted),
          sha256(np.asarray(accepted, dtype="<u8").tobytes()).hexdigest())
    print("Event ceiling, harmonic ceiling", upper, mass)
    return accepted, mass


def strata(first, size):
    start = 1 << max(4, first.bit_length()-1)
    boundaries = list(range(0, start, start//16))
    while start < size:
        boundaries.extend(range(start, min(size, 2*start), start//16))
        start *= 2
    boundaries.append(size)
    return np.asarray(boundaries, dtype=np.int64)


def log_floor(n, first, second, count):
    """Sum of x-x² at x=(.520-X)/2 and X=weighted count/prefix size."""
    total = Fraction(first, count)
    squares = Fraction(second, count*count)
    shift = Fraction(TARGET)/2
    return n*(shift-shift**2)+(shift-Fraction(1, 2))*total-squares/4


def simultaneous(values, bins, accepted, seed=20261221489):
    order = bins.argsort(kind="stable")
    sorted_bins = bins[order]
    sizes = np.bincount(bins)
    counts = sizes.cumsum()
    thresholds = np.flatnonzero(sizes)
    assert len(thresholds) <= 2949 and len(thresholds)*D(-32).exp() < units.RISK/2
    first = int(counts[thresholds[0]])
    edges = strata(first, len(values))
    widths = np.diff(edges)
    # The total selected stratum mass including any partial stratum is deterministic.
    ends = edges[np.searchsorted(edges, counts[thresholds])]
    assert np.all(16*ends <= 17*counts[thresholds])
    n = len(accepted)
    assert n*len(values)**2 < 1 << 63
    first_sum = np.zeros(len(counts), dtype=np.int64)
    second_sum = np.zeros_like(first_sum)
    rng = np.random.default_rng(seed)
    ranks_hash = sha256()
    for start in range(0, n, CHUNK):
        group = accepted[start:start+CHUNK]
        ranks = rng.integers(edges[:-1], edges[1:], size=(len(group), len(widths)))
        ranks_hash.update(ranks.astype("<u4").tobytes())
        sampled = values[order[ranks]].tolist()
        totals = np.zeros((len(group), len(counts)), dtype=np.int64)
        for row, k in enumerate(group):
            q = (k << 24)+1
            sign = 1-2*(k % 2)
            selected = [mp.jacobi(d, q) == sign for d in sampled[row]]
            np.add.at(totals[row], sorted_bins[ranks[row]], selected*widths)
        totals.cumsum(axis=1, out=totals)
        first_sum += totals.sum(axis=0)
        second_sum += (totals*totals).sum(axis=0)
    worst = min((log_floor(n, int(first_sum[j]), int(second_sum[j]), int(counts[j])),
                 int(counts[j]), int(j)) for j in thresholds)
    means = first_sum[thresholds]/(n*counts[thresholds])
    print("Price prefixes, first, strata, sampled ranks, digest", len(thresholds),
          first, len(widths), n*len(widths), ranks_hash.hexdigest())
    print("Empirical min, max, full", means.min(), means.max(), means[-1])
    print("Minimum log bound, size and bin", float(worst[0]), worst[1], worst[2])
    return worst[0] >= 32


def run():
    parity_controls()
    accepted, mass = harmonic()
    values, primes, bins, menu, retry, fixed = units.price_inputs()
    physical(values, primes)
    known = [q >> 24 for q in primes]
    row = units.covariance(known, multiplier=1)
    passed = simultaneous(values, bins, accepted)
    remainder = D(1)/510
    all_match = (-mass-remainder).exp()
    survival = (-mass*TARGET-remainder).exp()-D("1e-30")
    alpha = survival.quantize(D(".0001"), rounding=ROUND_FLOOR)
    variance = (1-(1-row)*alpha).quantize(D(".001"), rounding=ROUND_CEILING)
    print("All-match, tested floor, rounded fraction, mean, variance coefficient",
          round(all_match, 10), round(survival, 10), alpha, alpha*grid.LIVE, variance)
    if not passed or alpha*79 < D(".90")*32 or row >= D(".38"):
        print("Predeclared gate failed")
        return
    units.pricing(alpha, variance, menu, retry, fixed)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with localcontext() as context:
        context.prec = 55
        run()
