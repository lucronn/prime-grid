"""Matched archive controls and bounds on local selection multipliers."""

import resource
from math import prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_inspector_transfer import TARGET, subset_sums
from grid_knownresidual import exponents

T = 2**44
M = 2**43
S = 580_224_705
C = 840


def panels(indices):
    split = 21
    left = subset_sums(indices[:split])
    right = subset_sums(indices[split:])
    order = left.argsort(kind="stable")
    left = left[order]
    for total in (TARGET, TARGET + 1):
        rows = []
        for i in np.flatnonzero((right <= total) & (right >= total - left[-1])):
            match = total - right[i]
            lo = left.searchsorted(match, side="left")
            hi = left.searchsorted(match, side="right")
            rows.extend((int(i) << split) + int(j) for j in order[lo:hi])
        assert len(set(rows)) == len(rows)
        assert all(
            sum(u for j, u in enumerate(indices) if m >> j & 1) == total for m in rows
        )
        yield rows


def screen(indices):
    primes = [p for p in range(17, 65537, 8) if fmpz(p).is_prime()]
    q = np.array(primes, dtype=np.int64)
    for cut in [4096, 65536]:
        print(
            "Cutoff, local survival law",
            cut,
            prod(1 - 4 / (p - 1) for p in primes if p <= cut),
        )
    terms = [
        np.array([pow(2, p, r) - 1 for r in primes], dtype=np.int64) for p in indices
    ]
    # Use every prime through 65536 for a separate scalar spot check.
    trial = fmpz(prod(p for p in range(2, 65537) if fmpz(p).is_prime()))
    scalar = [pow(fmpz(2), p, trial) - 1 for p in indices]
    expected = [
        [(1250, 439, 311), (1315, 500, 380)],
        [(1273, 447, 338), (1283, 476, 352)],
    ]
    for index, rows in enumerate(panels(indices)):
        counts = [[0, 0, 0], [0, 0, 0]]
        for i, mask in enumerate(rows):
            m = mask
            x = 8
            while m:
                x = (x * terms[(m & -m).bit_length() - 1]) % q
                m &= m - 1
            y = x * x % q
            hit = np.flatnonzero((y * y + 1) % q == 0)
            first = q[hit[0]] if len(hit) else 65537
            if i % 257 == 0:
                other = 8
                for j, r in enumerate(scalar):
                    if mask >> j & 1:
                        other = other * r % trial
                assert (pow(other, 4, trial) + 1).gcd(trial) == prod(
                    primes[j] for j in hit
                )
            group = counts[int(not (mask & 1))]
            group[0] += 1
            group[1] += int(first > 4096)
            group[2] += int(first > 65536)
        assert list(map(tuple, counts)) == expected[index]
        print("Exponent sum, with 61, without 61", TARGET + index, *counts)


def forced(bits):
    """Upper log multiplier from all eligible primes in (T, 2**bits]."""
    a = arb(T).log()
    b = arb(2).log() * bits
    assert b > a
    error = 4 * (1 / a - 1 / b + 3 / (2 * a**2) + 1 / (2 * b**2)) / C
    return (b / a).log() + error + 20 / (T - 5)


def heights():
    pairs = (3**43 - 1) // 2
    total_bits = pairs * (4 * S + 1) + 2 * (S + 1) ** 2 + M * 2_000_001 * (4 * S + 16)
    gain = (forced(100) + arb(4) * total_bits / (100 * (2**100 - 5))).exp()
    assert gain < arb("2.304")
    print("Height budget and lift", total_bits, gain.str(10))
    upper = forced(4_839_100).exp()
    assert upper < 110_000
    print("Lift through a 4839100-bit cutoff", upper.str(12))


def companions():
    y = 2**45
    u = arb(y).log()
    step = arb(4) / (y - 4)
    mu = arb(16) * M * (arb(y) / (y - 5)) ** 2 * (arb(1) / 4 + 3 / (C * u)) / (y * u)
    x = arb("1.057").log() - forced(45)
    assert x > mu
    log_bound = ((x - mu - x * (x / mu).log()) / step + arb(M).log()) / arb(10).log()
    assert log_bound < -40_000_000
    print(
        "Mean, step, threshold, log10 union",
        mu.str(10),
        step.str(10),
        x.str(10),
        log_bound.str(10),
    )


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (7, 8))
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    indices = [p for p in exponents() if 61 <= p <= 82_589_933]
    assert len(indices) == 43 and sum(indices) == S and indices[0] == 61
    heights()
    companions()
    screen(indices)
    print("CPU seconds", process_time() - start)
