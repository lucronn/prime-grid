"""Bound prime discovery after an arbitrary ranking of a visible sieve history."""
from collections import Counter
from fractions import Fraction
from math import factorial, gcd, isqrt

import numpy as np
from flint import arb, ctx

from grid_order_new_theta36_rowjump import DOMAIN, N, ROWS, TEST_BITS, TWO, WIDTH, YEAR_BITS


START_BITS = 221_243_946
MARGIN = 180_000
GUESSES = YEAR_BITS // TEST_BITS
# Cutoff exponent, visible rows, fully disclosed residue limit, tail allowance.
CASES = (
    (36, ROWS, 11_200_000, 12_750_000),
    (38, ROWS, 11_200_000, 7_800_000),
    (39, ROWS, 11_200_000, 5_100_000),
    (40, ROWS, 11_200_000, 1_490_000),
    (46, 12_800, 9_100_000, 1_830_000),
    (46, 12_900, 9_000_000, 1_090_000),
    (50, 11_300, 8_100_000, 2_260_000),
    (50, 11_450, 8_000_000, 1_070_000),
)


def verify_theta(extra_limits=()):
    """Upper-bound the prime log sum by grouping exact counts in short bins."""
    limits = sorted({case[2] for case in CASES}.union(extra_limits))
    width = 160
    assert all(limit % width == 0 for limit in limits)
    primes = np.ones(limits[-1] + 1, dtype=np.bool_)
    primes[:2] = False
    for p in range(2, isqrt(limits[-1]) + 1):
        if primes[p]:
            primes[p*p::p] = False
    counts = primes[1:].reshape(-1, width).sum(axis=1)
    total = arb(0)
    for idx, count in enumerate(counts, start=1):
        endpoint = idx * width
        total += int(count) * arb(endpoint).log()
        if endpoint in limits:
            assert total < arb("1.0005") * endpoint
            print("B, theta(B)/B upper", endpoint, (total / endpoint).str(12))


def wheel(log_x):
    """Dusart 6.12 at a real cutoff x."""
    assert log_x >= arb(2973).log()
    center = arb.const_euler().exp() * log_x
    error = arb("0.2") / log_x**2
    return center * (1 - error), center * (1 + error)


def rectangle_cost(bits, rectangles, limit):
    """Add L2 bounds for correlated rectangles, counting overlapping cells each time."""
    area = sum(rows*width for rows, width in rectangles)
    assert 0 < area <= ROWS*WIDTH
    cutoff = TWO**bits
    b, t = arb(limit).log(), cutoff.log()
    low_b, high_b = wheel(b)
    low_y, high_y = wheel(t)
    assert 2 * area / low_b < limit < cutoff
    a_plus, a_minus = area*b/low_b, area*b/high_b
    linear = area*b/low_b - area*t/high_y + a_plus*(t/b).log()
    integral = a_plus/limit * (1/b - 1/b**2 + 2/b**3)
    quadratic = a_minus * (area/(limit*high_b) - area/(cutoff*low_y) - integral)
    assert quadratic > 0
    deterministic = (arb("1.0005")*limit + 3*linear - 2*quadratic) / TWO.log()

    def sigma(low):
        return sum((rows*width/low*(1 + arb(rows-1)/DOMAIN)
                    + 18*(rows/low)**2 + TWO**-650).sqrt()
                   for rows, width in rectangles)

    deviation = bits * (sigma(low_b) + sigma(low_y) + 2*sigma(low_b)*(high_y/low_b).log())
    return deterministic, deviation


def cost_bound(bits, rows, limit):
    return rectangle_cost(bits, [(rows, WIDTH)], limit)


def nomination_factor(bits, margin):
    """Coefficient of the reciprocal Selberg level in the joint probability bound."""
    assert START_BITS < 2 * 110_622_000
    variance = bits * 110_622_000
    eta = (-arb(margin)**2 / (2*(variance + bits*arb(margin)/3))).exp()
    wheel_upper = wheel(bits*TWO.log())[1]
    factor = (1 + TWO**-80)*(1 + TWO**-492)*wheel_upper/(TWO.log()*(1-eta))
    return factor, eta


def discovery(bits, rows, limit, allowance):
    deterministic, deviation = cost_bound(bits, rows, limit)
    tail = (deviation / allowance)**2
    available = START_BITS - 128 - deterministic - allowance - 2*MARGIN
    level = int((available/2).floor().unique_fmpz())
    assert bits < level < N
    factor, eta = nomination_factor(bits, MARGIN)
    upper = tail + GUESSES*factor/level
    assert upper < arb("0.5")
    print("Depth, rows, B, cost bound, deviation, tail, level, Bernstein tail, discovery percent",
          bits, rows, limit, deterministic.str(14), deviation.str(12), tail.str(12),
          level, eta.str(12), (100*upper).str(12))


def check_constants():
    assert GUESSES == 731 and N == START_BITS + 110_948_864
    assert (1 + TWO**-988_998)**79 < 1 + TWO**-492
    assert wheel(28*TWO.log())[1] < 36
    assert 2*wheel(50*TWO.log())[1].log() < 10
    assert arb(10).exp() < TWO**15
    error = arb(10)**256/factorial(256) + 3*TWO**(50*256 + 49 + 15 - START_BITS)
    assert error < TWO**-820 and 3*(ROWS*WIDTH)**2*error < TWO**-650
    folds = 1 << 27
    inflation = 2*folds*TWO**(16 - 128)
    discrepancy = TWO**(3*(START_BITS - 128) - 17*folds)
    assert (1 + inflation)*(1 + discrepancy) < 1 + TWO**-80


def control():
    """Exhaust a complete CRT period, including duplicate rows and shared hits."""
    q, d, v, rows, width = 17, 100, 7, (0, 1, 1, 3), 3
    offsets = [1 + q*(d + t*v + i) for t in rows for i in range(width)]
    period = 30*7*11*13
    counts = Counter()
    expected = {}
    for z in range(period):
        active = [a for a in offsets if gcd(a + q*z, 30) == 1]
        mean = Fraction(len(offsets)*8, 30)
        trace = [z % 30]
        probability = Fraction(1, 30)
        for p in (7, 11, 13):
            roots = {-a*pow(q, -1, p) % p for a in active}
            hit = z % p in roots
            trace.append(z % p if hit else None)
            probability *= Fraction(1 if hit else p - len(roots), p)
            survivors = [a for a in active if (a + q*z) % p]
            removed = len(active) - len(survivors)
            assert hit == (removed > 0)
            b = mean / p
            assert 2*b <= 1
            cost = 1 if hit else Fraction(2*len(roots), p)
            assert cost <= 2*b + (1-2*b)*removed + 2*max(0, len(active)-mean)/p
            mean -= b
            active = survivors
        assert active == [a for a in offsets if gcd(a + q*z, period) == 1]
        key = tuple(trace)
        counts[key] += 1
        assert expected.setdefault(key, probability) == probability
    assert sum(expected.values()) == 1
    assert all(expected[key]*period == count for key, count in counts.items())
    print("Complete starts, distinct transcripts", period, len(counts))


if __name__ == "__main__":
    ctx.prec = 1100
    ctx.threads = 1
    check_constants()
    ctx.prec = 192
    verify_theta()
    for case in CASES:
        discovery(*case)
    control()
