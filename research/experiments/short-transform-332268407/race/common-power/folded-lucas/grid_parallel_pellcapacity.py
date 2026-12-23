"""Upper bound on sum 1/(s + j log2(3)) for a width-limited selection."""

from fractions import Fraction
from functools import cache
from math import gcd, lcm, prod

import numpy as np

from grid_parallel_pellternary import DEEP_LIMIT, S, T
from grid_strip_holdout import small_primes

WHEELS = (720, 1008, 1680)
PERIOD = lcm(*WHEELS)
PREFIX = 128
SCALE = 1024
LOW = 6 * SCALE
HIGH = 64 * SCALE
LAST = T // 6


def occupancy():
    """Maximal surviving count in k successive terms of a progression."""
    bounds = np.full((PREFIX + 1, PERIOD), PREFIX, dtype=np.int64)
    for m in WHEELS:
        modulus = prod(p for p in small_primes(DEEP_LIMIT) if p > 3 and pow(3, m, p) == 1)
        two = pow(2, S, modulus)
        allowed = np.array(
            [gcd(1 + two * pow(3, j, modulus), modulus) == 1 for j in range(m)],
            dtype=np.uint8,
        )
        best = np.zeros((PREFIX + 1, m), dtype=np.int64)
        starts = np.arange(m)[None, :]
        offsets = np.arange(PREFIX)[:, None]
        # Reversing a finite progression exchanges r and -r.
        for r in range(m // 2 + 1):
            entries = allowed[(starts + offsets * r) % m]
            counts = np.cumsum(entries, axis=0, dtype=np.uint8)
            best[1:, r] = best[1:, -r] = counts.max(axis=1)
        np.minimum(bounds, best[:, np.arange(PERIOD) % m], out=bounds)
    increments = np.diff(bounds, axis=0)
    assert increments.min() == 0 and increments.max() == 1
    return bounds


def weight_table(bounds):
    """Round the normalized weights upward before integer summation by parts."""
    weights = np.zeros((PREFIX + 1, PREFIX), dtype=np.int64)
    for n in range(1, PREFIX + 1):
        least_step = (T + n - 1) // n
        for i in range(n):
            denominator = (1000 * S + 1584 * i * least_step) ** 2
            weights[n, i] = (SCALE * (1000 * S) ** 2 + denominator - 1) // denominator
    return weights @ np.diff(bounds, axis=0)


def scores(steps, table, slope, excess):
    """Bound SCALE times the weighted occupancy of each period in steps."""
    n = (T - 1) // steps + 1
    residue = steps % PERIOD
    upper = table[np.minimum(n, PREFIX), residue]
    long = n > PREFIX
    if long.any():
        d = steps[long]
        r = residue[long]
        divisor = 1000 * S + 1584 * T
        integral = (1000 * S * T + divisor - 1) // divisor
        numerator = SCALE * (slope[r] * (d + integral) + excess[r] * d)
        upper[long] = (numerator + PREFIX * d - 1) // (PREFIX * d)
    return np.minimum(upper, SCALE * n)


def widths(steps):
    """Bound log2 Phi_d(3) using only the prime divisors of d through 47."""
    phi = steps.copy()
    for p in small_primes(47):
        multiples = phi[-int(steps[0]) % p :: p]
        multiples -= multiples // p
    return (1585 * phi + 999) // 1000 + 2


@cache
def distribution():
    """Accumulate period widths by score, retaining the excess beyond HIGH."""
    assert 2**1584 < 3**1000 < 2**1585
    assert PREFIX < 256
    assert 5 * SCALE * LAST * (T + LAST) < 2**63
    bounds = occupancy()
    table = weight_table(bounds)
    slope = bounds[-1]
    excess = (PREFIX * bounds - np.arange(PREFIX + 1)[:, None] * slope).max(axis=0)
    histogram = np.zeros(HIGH + 1, dtype=np.int64)
    overflow = 0
    chunk = 500_000
    for start in range(1, LAST + 1, chunk):
        steps = np.arange(start, min(LAST + 1, start + chunk), dtype=np.int64)
        score = scores(steps, table, slope, excess)
        bits = widths(steps)
        clipped = np.minimum(score, HIGH)
        np.add.at(histogram, clipped, bits)
        overflow += int(bits @ (score - clipped))
    return np.cumsum(histogram[::-1])[::-1], overflow


def capacity(width):
    """Bound the reciprocal sum for screened labels with log2(lcm) <= width."""
    if width < 0:
        raise ValueError("Expected a nonnegative bit budget")
    if width == 0:
        return Fraction(0)
    cumulative, overflow = distribution()
    # Every threshold in [LOW, HIGH] yields a valid bound. Use the smallest.
    threshold = HIGH - int(np.searchsorted(cumulative[::-1], width))
    threshold = max(LOW, threshold)
    extra = overflow + int(cumulative[threshold + 1 :].sum())
    return Fraction(threshold * width + extra, SCALE * S**2)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    for budget in (243_027_929_583, 10**13, 10_937_000_000_000, 11_000_000_000_000):
        bound = capacity(budget)
        print("Width and exact reciprocal-sum bound", budget, bound)
