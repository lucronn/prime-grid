"""Check sieve bounds for arbitrary degree-two through degree-four binary queries."""

from itertools import combinations
from math import factorial, gcd, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_flat_transfer import mertens
from grid_strip_holdout import small_primes

QUERIES = {2: 3500, 3: 950, 4: 200}
GRIDS = {
    "Proth": (166_096_403, (9616, 2402, 599)),
    "step": (221_243_945, (12810, 3201, 799)),
}


def transfer(degree, length, rate):
    """Majorize suffix weights by a positive vector on seven binary digits."""
    size = 128
    scale = arb.pi() / (size * 2**degree)
    weights = [(scale * min(i, size - 1 - i)).cos() ** length for i in range(size)]
    vector = [arb(1)] * size
    limit = arb(2) ** rate
    for _ in range(70):
        previous = vector
        vector = [
            w * (previous[(2 * i) % size] + previous[(2 * i + 1) % size])
            for i, w in enumerate(weights)
        ]
    assert min(previous) > 0 and max(previous) < 2**22 * min(previous)
    assert all(v < limit * p for v, p in zip(vector, previous, strict=True))


def bounds():
    two = arb(2)
    log_two = two.log()
    primes = list(small_primes(719))[1:]
    assert prod(primes).bit_length() == 989
    assert (
        sum((arb(3).log() - arb(p).log() / 5) / log_two for p in primes if p < 243) < 18
    )
    sieve = mertens(84 * log_two, 1)
    assert (sieve / 2).log() < 4
    assert arb(4) ** 128 / factorial(128) < two**-460
    error = two ** (989 - 1080)
    large_primes = 332_192_811 // 84
    step_ratio = 1 + two**-60
    assert (1 - two**-84) ** (-large_primes) < step_ratio
    for degree, queries in QUERIES.items():
        multiplier = 4 ** (degree - 2)
        transfer(degree, 64 * multiplier, arb("0.02"))
        transfer(degree, 20 * multiplier, arb("0.37"))
        scale = arb.pi() / 2**degree
        near = prod((scale * 63 / (128 * 2**j)).cos() for j in range(5))
        moderate = (scale / 4).cos() ** 6
        drop = arb("0.14") / multiplier
        assert max(near, moderate) < two ** (-drop)
        for name, (bits, counts) in GRIDS.items():
            level = (bits // (40 * multiplier) - 989) // 2
            assert 127 * 84 < 2 * level and 2 * level + 989 < 2**27
            assert mertens(2 * level * log_two, 1) ** 3 < two**81
            # Exponents include summing all denominator groups, then normalizing the leaf.
            overhead = 81 + 19 + 29 + 27 + degree * queries
            early = (
                overhead
                + arb("0.76") * 40
                + drop * (128 * multiplier + 1)
                - 2 * (arb("0.76") * bits * drop).sqrt()
            )
            late = overhead - arb("0.06") * bits / (128 * multiplier)
            assert max(early, late) < -1080
            cap = (2 * step_ratio / (level * log_two) + error) / (
                2 / sieve - two**-460 - error
            )
            count = counts[degree - 2]
            assert (1 - cap) ** count < arb("0.5") < (1 - cap) ** (count - 1)
            print(
                name,
                degree,
                "level, log2 errors, cap, percent in 14, tests",
                level,
                early.str(7),
                late.str(7),
                cap.str(11),
                (100 * (1 - (1 - cap) ** 14)).str(11),
                count,
            )


def phase_checks():
    """Enumerate all Boolean phases on four bits, modulo constant terms."""
    words = np.arange(16)
    points = [(a, g) for g in range(3, 32, 2) for a in range(1, g) if gcd(a, g) == 1]
    num, den = np.array(points).T
    phases = np.exp(2j * np.pi * (words[:, None] * num % den) / den) / len(words)
    functions = np.ones((1, len(words)), dtype=np.int8)
    comparisons = 0
    for degree in range(1, 5):
        for digits in combinations(range(4), degree):
            mask = sum(1 << j for j in digits)
            sign = 1 - 2 * ((words & mask) == mask).astype(np.int8)
            functions = np.vstack((functions, functions * sign))
        if degree == 1:
            continue
        envelope = np.ones_like(den, dtype=float)
        for j in range(4):
            t = (num << (j + degree)) % den
            envelope *= np.cos(np.pi * np.minimum(t, den - t) / den / 2**degree)
        for chunk in np.split(functions, len(functions) // 512):
            assert np.all(np.abs(chunk @ phases) <= envelope + 1e-12)
        comparisons += len(functions) * len(points)
    print("Individual polynomial and frequency checks", comparisons)


def patterns(x, bits, degree):
    """Reuse the seeded lower-bit functions on the two disjoint halves."""
    rng = np.random.default_rng(20261219 + degree)
    leaf = np.zeros(len(x), dtype=np.uint8)
    for bit in range(3):
        for _ in range(24):
            mask = sum(1 << int(j) for j in rng.choice(bits - 1, degree, replace=False))
            leaf ^= ((x & mask) == mask).astype(np.uint8) << bit
    return leaf


def adaptive_stride():
    """Learn the best screened rate for each quadratic pattern across eight progressions."""
    bits, q = 14, 30
    steps = (1, 7, 11, 13, 17, 19, 23, 29)

    def outcomes(x):
        k = 19 + 30 * (
            (1 << 24) + np.arange(8)[:, None] + 8 * np.array(steps)[:, None] * x
        )
        assert k.max() < 1 << q
        n = 1 + (k << q)
        assert np.all(n % 120 == 17)
        keep = np.ones_like(n, dtype=bool)
        for p in small_primes(127):
            keep &= n % p != 0
        labels = n[keep].tolist()
        prime = np.zeros_like(keep)
        prime[keep] = [bool(fmpz(v).is_prime()) for v in labels]
        assert all(
            (pow(3, (v - 1) // 2, v) == v - 1) == truth
            for v, truth in zip(labels, prime[keep], strict=True)
        )
        return keep, prime

    train = np.arange(2 ** (bits - 1))
    keep, prime = outcomes(train)
    chosen = []
    answers = patterns(train, bits, 2)
    for answer in range(8):
        group = answers == answer
        counts = keep[:, group].sum(axis=1)
        assert counts.min() > 0
        chosen.append(int(np.argmax(prime[:, group].sum(axis=1) / counts)))
    targets = np.array(chosen)[answers]
    print("Chosen strides", [steps[j] for j in chosen])
    for blocks in (range(1, 2), range(2, 8)):
        active = hits = 0
        uniform = matched = variance = 0.0
        for block in blocks:
            test = train + block * len(train)
            assert np.array_equal(answers, patterns(test, bits, 2))
            keep, prime = outcomes(test)
            picks = keep[targets, train]
            active += int(picks.sum())
            hits += int(prime[targets, train].sum())
            uniform += picks.sum() * prime.sum() / keep.sum()
            totals = keep.sum(axis=1)
            count = np.bincount(targets[picks], minlength=8)
            rate = prime.sum(axis=1) / totals
            matched += np.dot(count, rate)
            variance += np.sum(
                count * rate * (1 - rate) * (totals - count) / (totals - 1)
            )
        print(
            "Blocks, picks, prime hits, uniform mean, matched mean and SD",
            blocks,
            active,
            hits,
            round(float(uniform), 3),
            round(float(matched), 3),
            round(float(variance) ** 0.5, 3),
        )


def holdout():
    """Fit three polynomial bits per degree on one half, score the other."""
    bits, q = 18, 22
    x = np.arange(2**bits, dtype=np.uint64)
    n = 1 + ((2 ** (bits + 1) + 1 + 2 * x) << q)
    keep = n % 3 == 2
    for p in small_primes(127):
        keep &= n % p != 0
    x = x[keep]
    labels = n[keep].tolist()
    primes = np.array([bool(fmpz(v).is_prime()) for v in labels])
    assert all(
        (pow(3, (v - 1) // 2, v) == v - 1) == flag
        for v, flag in zip(labels, primes, strict=True)
    )
    train = x < 2 ** (bits - 1)
    print("Survivors and primes on both halves", len(x), int(primes.sum()))
    for degree in QUERIES:
        leaf = patterns(x, bits, degree)
        rates = np.array([primes[train & (leaf == j)].mean() for j in range(8)])
        chosen = leaf == int(rates.argmax())
        picks = chosen & ~train
        print(
            "Degree, leaf, training rate, fresh hits, picks, uniform mean",
            degree,
            rates.argmax(),
            round(float(rates.max()), 6),
            int(primes[picks].sum()),
            int(picks.sum()),
            round(float(primes[~train].mean() * picks.sum()), 3),
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 180
    ctx.threads = 1
    start = process_time()
    bounds()
    phase_checks()
    holdout()
    adaptive_stride()
    print("CPU seconds", process_time() - start)
