"""Signed binary rotations as a shared, one-sided Mersenne prime screen."""
from hashlib import sha256
from math import expm1, fsum, gcd, log, prod
from random import Random
from statistics import median
from time import process_time, process_time_ns

import numpy as np
from flint import ctx, fmpz
from gmpy2 import mpz

from grid_census import (CURRENT, DATA, GAMMA, STEPS, YEAR, checked_ms,
                         extended_labels, pm1_model, range_data)
from principal_mersenne import individual
from principal_mersenne_triples import batches

BITS = 8 * 320_000_000_000 * YEAR
WORD_BITS = 88


def orbit_count(p):
    """One mark per signed rotation class, using a power with a short exponent."""
    n = (1 << p) - 1
    count = visited = 0
    for words in batches(p):
        value = words.copy()
        for digit in bin(2*p)[3:]:
            value = value * value % n
            if digit == "1":
                value = value * words % n
        marked = np.gcd(value + n - 1, n) > 1
        if p <= 17:
            literal = np.zeros(len(words), dtype=bool)
            for j in range(p):
                literal |= np.gcd(words + (1 << j), n) > 1
                literal |= np.gcd(words + n - (1 << j), n) > 1
            assert np.array_equal(literal, marked)
        visited += len(words)
        count += int(marked.sum())
    assert visited * 2*p == n - 1
    return visited, count


def exact_controls():
    widths = [5, 7, 11, 13, 17, 19, 23, 29]
    primes = individual(widths)
    # Known small test fixtures, independent of the signed-word enumeration.
    fixtures = {11: (23, 89), 23: (47, 178481), 29: (233, 1103, 2089)}
    for p in widths:
        n = (1 << p) - 1
        parts = fixtures.get(p, (n,))
        assert prod(parts) == n and all(fmpz(q).is_prime() for q in parts)
        start = process_time()
        visited, count = orbit_count(p)
        assert count * 2*p == n - prod(q - 2*p for q in parts)
        assert count % (2*p) == len(parts)
        assert (count == 1) == (p in primes) == bool(fmpz(n).is_prime())
        print("p, signed orbits, marked, residue, seconds",
              p, visited, count, count % (2*p), round(process_time() - start, 4))


def probe(x, widths, moduli, shared):
    """Return a boolean verdict per candidate. Keep the full power only for reuse."""
    assert x < 1 << (widths[0] - 1)
    if x == 0 or x.bit_count() == 1:
        return [False] * len(widths)
    answers = []
    previous = 0
    power = mpz(1)
    for p, n in zip(widths, moduli, strict=True):
        if shared:
            power *= x**(p - previous)
            previous = p
            y = power % n
        else:
            y = pow(x, p, n)
        answers.append(gcd(y*y - 1, n) != 1)
    return answers


def timed_controls():
    widths = [p for p in range(127, 1000, 2) if fmpz(p).is_prime()]
    moduli = [(mpz(1) << p) - 1 for p in widths]
    truth = individual(widths)
    assert truth == [p for p, n in zip(widths, moduli) if fmpz(int(n)).is_prime()]
    rng = Random(20261219)
    words = [mpz(rng.getrandbits(WORD_BITS)) for _ in range(32)]
    assert all(x.bit_count() > 1 for x in words)
    direct = [[gcd(pow(int(x), 2*p, int(n)) - 1, int(n)) > 1
               for p, n in zip(widths, moduli)] for x in words]
    for shared in (True, False):
        assert direct == [probe(x, widths, moduli, shared) for x in words]
    flagged = np.logical_or.accumulate(direct, axis=0).sum(axis=1)
    print("Widths, primes, probes, rejected after 1, 4, 16, 32",
          len(widths), truth, len(words)*len(widths), flagged[[0, 3, 15, 31]].tolist())
    plans = [(0, False)] + [(k, shared) for k in (1, 4, 16, 32) for shared in (False, True)]
    timings = {plan: [] for plan in plans}
    for _ in range(5):
        rng.shuffle(plans)
        for count, shared in plans:
            start = process_time_ns()
            remaining = widths
            mod = moduli
            for x in words[:count]:
                rejected = probe(x, remaining, mod, shared)
                remaining = [p for p, out in zip(remaining, rejected) if not out]
                mod = [n for n, out in zip(mod, rejected) if not out]
            found = individual(remaining)
            timings[count, shared].append((process_time_ns() - start) / 1e6)
            assert found == truth and len(remaining) == len(widths) - (flagged[count-1] if count else 0)
    print("Median ms with early exits and survivor LL",
          {k: round(median(v), 4) for k, v in timings.items()})


def archive():
    p, depth, old, pm = range_data()
    p, depth = extended_labels(p, depth, old)
    assert sha256(p.astype("<u4").tobytes()).hexdigest() == (
        "2790562c747e6e7b0054112f1de70ab4cefaf7f29b69e273be6886fa96684f11")
    assert len(p) == 2_329_806 and depth.min() == 76 and depth.max() == WORD_BITS
    survival = pm1_model(DATA / "pm1prob.c")
    probability = (depth - 1) / (GAMMA * p)
    for label, bounds in pm.items():
        i = p.searchsorted(label)
        assert p[i] == label
        probability[i] /= survival(label, *bounds)
    hazard = -np.log1p(-probability)
    assert abs(fsum(hazard) - 0.78033756) < 1e-7
    return p, depth, hazard


def budget():
    p, depth, hazard = archive()
    maximum = (p - 1) // depth
    delta = np.ldexp((2 * p * maximum).astype(float), -depth)
    previous = p.searchsorted(CURRENT)
    assert p[previous] == CURRENT
    print("Current p, depth, probe probability cap", CURRENT, depth[previous], delta[previous])
    step = checked_ms()["checked_ms"] / 1000
    assert 15 * (int(p.min()) - STEPS) * step > YEAR
    free = fsum(np.sort(hazard)[-14:])
    print("Top 14 hazard", free)
    for bits in (64, 68, 69, 70, 72, 76, 88):
        ceiling = np.ldexp((2 * p * maximum).astype(float), -np.minimum(depth, bits))
        assert np.all(ceiling < 1)
        expense = p / ceiling
        order = np.argsort(-(hazard / expense))
        costs, gains = expense[order], hazard[order]
        spent, gained = costs.cumsum(), gains.cumsum()
        index = int(spent.searchsorted(BITS))
        fraction = 0
        exposure = free + fsum(gains[:index])
        if index < len(costs):
            before = fsum(costs[:index])
            fraction = (BITS - before) / costs[index]
            assert 0 <= fraction <= 1
            exposure += fraction * gains[index]
        exposure = min(exposure, fsum(hazard))
        cutoff = int(gained.searchsorted(log(2) - free))
        part = (log(2) - free - fsum(gains[:cutoff])) / gains[cutoff]
        assert 0 < part <= 1
        minimum = (fsum(costs[:cutoff]) + part * costs[cutoff]) / BITS
        print("Bits, largest cap, fractional items, one-year probability ceiling,",
              "minimum transfer years for 50%", bits, ceiling.max(),
              index + fraction, -expm1(-exposure), minimum)
    print("Maximum hazard per charged bit and maximizing p",
          (hazard * delta / p).max(), p[(hazard * delta / p).argmax()])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    started = process_time()
    exact_controls()
    timed_controls()
    budget()
    print("CPU seconds", round(process_time() - started, 3))
