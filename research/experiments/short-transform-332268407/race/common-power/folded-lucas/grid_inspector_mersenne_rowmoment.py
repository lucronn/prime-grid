"""Real moments of a signed square row and a randomized half-window test."""

import resource
from math import exp, log, pi, sqrt
from random import Random
from time import process_time

import numpy as np
from gmpy2 import jacobi

from grid_inspector_mersenne_foldsum import ll


def bounds():
    p = 332_192_831
    reciprocal = (1 + log(p)) / (2 * p)
    assert reciprocal < 3.2e-8
    for copies in (1, 2):
        leading = sqrt(copies / 3) / pi
        tail = sqrt(copies * reciprocal / (4 * (1 - reciprocal)))
        second = copies / (4 * (1 - reciprocal))
        chance = (leading - tail - 0.05) ** 2 / second
        chance *= (1 - reciprocal) ** copies
        assert chance > (0.07 if copies == 1 else 0.08)
        print("copies and probability lower bound", copies, chance)
    assert exp(sqrt(2 / 29) / (1 - 1 / sqrt(2 * p))) < 1.31
    assert 288 < 2**9
    print(
        "300 misses, campaign union, ms per count",
        0.92**300,
        2_032_620 * 0.92**300,
        13_280 / 600,
    )


def unit(rng, m):
    while True:
        u = rng.randrange(1, m)
        if jacobi(u, m):
            return u


def windows(row):
    """The discrepancy on [t,t+H) at every t, including wrapped intervals."""
    h = len(row) // 2
    prefix = np.cumsum(np.concatenate(([0], row - 1, row[: h - 1] - 1)))
    return prefix[h:] - prefix[:-h]


def direct(m, u, t):
    """Visit a representative from each sign pair and include zero once."""
    h = m // 2
    count = int((-t) % m < h)
    for lo in range(1, h + 1, 65536):
        x = np.arange(lo, min(lo + 65536, h + 1), dtype=np.int64)
        count += 2 * np.count_nonzero((u * (x * x % m) - t) % m < h)
    return count - h


def aggregate(m, rng, draws):
    x = np.arange(m, dtype=np.int64)
    squares = x * x % m
    energies = set()
    signed_hits = pair_hits = 0
    for _ in range(draws):
        u = unit(rng, m)
        v = unit(rng, m)
        a = np.bincount(u * squares % m, minlength=m)
        b = np.bincount(v * squares % m, minlength=m)
        signed = a + a[-x]
        assert not np.any(signed & 1)
        signed //= 2
        single = windows(signed)
        left, right = windows(a), windows(b)
        t = rng.randrange(m)
        assert left[t] == direct(m, u, t)
        assert single[t] * 2 == left[t] + direct(m, -u, t)
        assert right[t] == direct(m, v, t)
        pair = jacobi(u, m) * left - jacobi(v, m) * right
        energies.add((int(signed @ signed), int(single @ single), int(left @ left)))
        signed_hits += np.count_nonzero(single)
        pair_hits += np.count_nonzero(np.abs(pair) > m**0.25 / 20)
    assert len(energies) == 1
    energy, single_var, raw_var = energies.pop()
    assert (energy == m) == (single_var == 0) == (signed_hits == 0)
    if energy == m:
        assert pair_hits == 0
    print(
        "M, energy/M, signed and raw variance, two hit fractions",
        m,
        *(round(x / m, 5) for x in (energy, single_var, raw_var)),
        round(signed_hits / (m * draws), 5),
        round(pair_hits / (m * draws), 5),
    )


def timings(p, rng):
    m = 2**p - 1
    u, v = unit(rng, m), unit(rng, m)
    t = rng.randrange(m)
    start = process_time()
    score = jacobi(u, m) * direct(m, u, t) - jacobi(v, m) * direct(m, v, t)
    mid = process_time()
    repeats = 10_000
    total = sum(ll(p) for _ in range(repeats))
    end = process_time()
    assert not total or score == 0
    print(
        "p, u, v, t, score, pair and LL microseconds",
        p,
        u,
        v,
        t,
        score,
        round((mid - start) * 1e6, 3),
        round((end - mid) * 1e6 / repeats, 3),
    )


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (3, 4))
    start = process_time()
    bounds()
    rng = Random(20261220)
    for m in (7, 31, 63, 127, 343, 511, 2047, 8191, 32767, 131071):
        aggregate(m, rng, 32)
    for p in (13, 17, 19, 23):
        timings(p, rng)
    print("CPU seconds", process_time() - start)
