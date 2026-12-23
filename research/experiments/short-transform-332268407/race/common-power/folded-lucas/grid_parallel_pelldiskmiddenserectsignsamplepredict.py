"""Companion-only selection on four panels of paired cubic values."""

import argparse
import resource
from collections import Counter
from fractions import Fraction
from math import gcd, prod
from random import Random
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import powmod

from grid_parallel_pelldiskmiddenserectsignsample import (
    STEP,
    D,
    certificate,
    grid,
    read_mask,
    trial,
)


def smaller(panel):
    cols, rows = grid()
    pool = Random(813).sample(list(rows), 128)
    if panel > 2:
        used = set(pool)
        unused = [q for q in rows if q not in used]
        pool = Random(814).sample(unused, 128)
    if panel % 2:
        probes, eps = pool[:64], 1
    else:
        probes, eps = pool[64:], -1
    primes = [p for p in range(19, 182, 18) if fmpz(p).is_prime()]
    assert primes[:2] == [19, 37]
    sieve = prod(primes)
    eligible = [s for s in cols if gcd(s, sieve) == 1]
    assert len(eligible) == 988 and len(probes) == 64
    print("Column and row counts", len(eligible), len(probes), primes)
    bases = 3 * np.multiply.outer(probes, eligible)
    partner = np.empty((len(primes), bases.size), dtype=bool)
    scale = np.empty(len(primes))
    for i, p in enumerate(primes):
        y = eps * (bases.ravel() % p) ** 3
        partner[i] = (y * y - y + 1) % p == 0
        scale[i] = 6 / (p - 1)
    score = np.prod(
        np.where(
            partner,
            1 / (1 - scale[:, None]),
            (1 - 2 * scale[:, None]) / (1 - scale[:, None]) ** 2,
        ),
        axis=0,
    )
    priority = np.argsort(-score, kind="stable")
    double = partner[0] & partner[1]
    print("Score range", score.min(), score.max())
    n = bases.size
    direct = np.zeros(n, dtype=bool)
    proven = np.zeros(n, dtype=bool)
    for pos, b0 in enumerate(bases.flat):
        b = int(b0)
        y = eps * b**3
        z = y * y + y + 1
        direct[pos] = gcd(z, sieve) == 1
        if not direct[pos]:
            continue
        # The cube comparison is necessary, then certify at the other primes.
        if powmod(2, (z - 1) // 3, z) != y % z:
            continue
        row, col = divmod(pos, len(eligible))
        actual = certificate(b, cols[eligible[col]], rows[probes[row]], 3, eps)
        assert bool(actual) == bool(fmpz(z).is_prime())
        proven[pos] = bool(actual)
    y = eps * (bases.ravel()[double] % (19 * 37)) ** 3
    assert np.all((y * y - y + 1) % (19 * 37) == 0)
    assert np.all(np.gcd(y * y + y + 1, 19 * 37) == 1)
    print("All, direct survivors, primes", n, direct.sum(), proven.sum())
    counts = []
    for which in [np.ones(n, dtype=bool), direct]:
        order = priority[which[priority]]
        group = order[: len(order) // 10]
        observed = int(proven[group].sum())
        counts.append(observed)
        expected = len(group) / len(order) * proven.sum()
        print(
            "Leading tenth, hits, expected, lift",
            len(group),
            observed,
            expected,
            observed / expected,
        )
    expected_counts = [
        (27073, 1867, 317, 182),
        (26860, 1853, 294, 155),
        (26974, 1822, 302, 172),
        (27017, 1796, 342, 188),
    ]
    assert (direct.sum(), proven.sum(), *counts) == expected_counts[panel - 1]


def concentration(multiplier, threshold):
    # Bound the sum of local positive changes by a periodic majorant.
    cutoff = (2**44 - 1) // STEP
    first = cutoff + 1
    period = 5 * 7 * 11 * 13
    count = sum(gcd(1 + STEP * k, period) == 1 for k in range(period))
    partial = Fraction(1, first**2) + Fraction(1, period * first)
    limit = Fraction(1, 3 * first - 1)
    mean = multiplier * count * partial * Fraction(3 * first, 9 * (3 * first - 1))
    mu = arb(mean.numerator) / mean.denominator
    step = arb(limit.numerator) / limit.denominator
    x = arb(threshold).log()
    assert x > mu
    # Exponential moment of a bounded nonnegative increment.
    tail = 3_566_711 * ((x - mu - x * (x / mu).log()) / step).exp()
    print("Ceiling, mean, tail", threshold, mu.str(12), tail.str(12))
    return tail


def model():
    cols, rows = grid()
    primes = trial()
    mask = np.frombuffer(read_mask(cols, rows, primes), np.uint8).reshape(
        len(rows), len(cols)
    )
    marginal = prod(1 - 2 * D / (p - 1) for p in primes)
    both = prod(1 - 4 * D / (p - 1) for p in primes)
    actual = np.bincount(mask.ravel())
    size = mask.size
    print(
        "Cells, actual masks, independent double, paired double",
        size,
        actual,
        size * marginal**2,
        size * both,
    )
    print("Loss ratio, predicted marginal", both / marginal**2, size * marginal)
    signed = (mask & 1) + (mask >> 1)
    assert int(signed.sum()) == 3_566_711
    n = signed.sum(axis=1)
    degree = Counter()
    for pair, count in zip(rows.values(), n, strict=True):
        for p in pair:
            degree[p] += int(count)
    busiest = max(min(degree[a], degree[b]) for a, b in rows.values()) - 1
    repeated = int(n.max())
    assert (busiest, repeated) == (38_041, 1389)
    print("Maximum other open contacts and row count", busiest, repeated)
    alone = concentration(1, "1.000006")
    contextual = concentration(2 * (busiest + repeated), "1.009")
    assert alone < arb("7.60e-9") and contextual < arb("4.35e-15")
    assert 13**4 * 35000 > 11**4 * 50000 and 15**4 > 50000
    rate = arb(236) / 10**9
    k = (2**44 - 1) // STEP
    loss = arb(1) / (9 * (k - 1))
    gain = rate * loss / (1 - rate)
    print("Gain from companion being composite", gain.str(12))
    upper = contextual + 2090000 * rate * arb("1.009")
    assert gain < arb("4.28e-14") and upper < arb("0.498")
    print("Union bound at 2.09M", upper)


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (8, 9))
    ctx.prec = 160
    t = process_time()
    parser = argparse.ArgumentParser()
    parser.add_argument("--panel", type=int, choices=(1, 2, 3, 4))
    panel = parser.parse_args().panel
    if panel:
        smaller(panel)
    else:
        model()
    print(process_time() - t)
