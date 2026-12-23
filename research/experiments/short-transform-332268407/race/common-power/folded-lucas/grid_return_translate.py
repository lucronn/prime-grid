"""Arithmetic checks for affine middle-trit identities and orbit interpolation."""

from fractions import Fraction
from math import gcd, lcm
from statistics import median
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_return_supply import M


def masked(x):
    # Store the preperiod to handle shifts whose denominator includes three.
    r, n = x.numerator % x.denominator, x.denominator
    seen = {}
    digits, power = 0, 1
    while r not in seen:
        seen[r] = (digits, power)
        trit, r = divmod(3 * r, n)
        digits = 3 * digits + int(trit == 1)
        power *= 3
    first_digits, first_power = seen[r]
    return Fraction(digits - first_digits, power - first_power)


def chi(h):
    assert h % 3
    return 1 if h % 3 == 1 else -1


def checks():
    count = 0
    for n in range(1, 21):
        for a in range(n):
            if gcd(a, n) > 1:
                continue
            x = Fraction(a, n)
            for h in (1, 2, 4, 5, 7, 8, 10, 11, 13):
                total = sum(masked(x + Fraction(r, h)) for r in range(h))
                assert total == Fraction(h - chi(h), 6) + chi(h) * masked(h * x)
                count += 1
    print("Translation sums", count)
    for m in range(4, 11):
        for d in range(1, 13, 2):
            n = 1 + (d << m)
            if n % 3 != 2:
                continue
            x = Fraction(1, n)
            initial = sum(masked(x + Fraction(j, d)) - Fraction(1, 6) for j in range(1, d))
            shifts = sum((-1)**j * (masked((1 << j) * d * x + Fraction(1, 2)) - Fraction(1, 6))
                         for j in range(m))
            assert initial + (-1)**m * shifts == 0
    print("Multiplier closure identities checked")


def canonical_samples():
    # y = 3^J x/T. Check the offsets at zero and the p-primary part
    # of y at x=1/p, including cases in which p divides T itself.
    tested = 0
    for p in (17, 113):
        for t in (1, 2, p):
            scale = 3**5
            y = Fraction(scale, t * p)
            order = p*p if p == t else p
            eta = Fraction((scale * pow(t*p // order, -1, order)) % order, order)
            assert (y - eta).denominator % p
            assert eta * t % 1
            for u in (1, 2, 5, p, p*p):
                for den in (1, 5, p, p*p):
                    for num in (0, 1, 2, -u*scale, -u*scale+1):
                        b = Fraction(num, den)
                        if (u*y + b).denominator % p == 0:
                            continue
                        first = b.denominator == 1
                        other = (u * eta - b).denominator == 1
                        assert first == other
                        tested += 1
    print("Short-period offset checks", tested)


def orbit(m, d, stride):
    p = 1 + (d << m)
    width = 12 * d*d
    assert m >= 5 and p >= 6 * width * stride
    assert fmpz(p).is_prime() and p % 3 == 2 and (2**360-1) % d == 0
    active = np.zeros(p, dtype=np.int64)
    x = 1
    while not active[x]:
        active[x] = 1
        x = 3*x % p
    size = int(active.sum())
    assert x == 1 and size % (1 << m) == 0
    # All cyclic windows in order of their first point along the stride.
    ordered = active[np.arange(p, dtype=np.int64) * stride % p]
    partial = np.cumsum(np.r_[0, ordered, ordered[:width-1]])
    windows = partial[width:] - partial[:-width]
    assert p * int(windows @ windows) - (size * width)**2 <= p*p * width
    assert 32 * np.count_nonzero(windows == 0) <= 3*p

    cells = 1
    while 3 * cells * 2 * width * stride <= p:
        cells *= 3
    starts = np.flatnonzero(active)
    groups = (starts % stride) * cells + starts * cells // p
    histogram = np.bincount(groups, minlength=cells * stride)
    complete = np.all(histogram.reshape(-1, 3) > 0, axis=1)
    turns = int(complete.sum())
    assert 16 * np.count_nonzero(histogram == 0) <= 3 * cells * stride
    assert 48 * turns >= 7 * cells * stride
    assert 3456 * turns * d*d > 7*p

    # Verify with eight more middle trits than are needed to identify a cell.
    depth = 0
    while 3**depth < cells:
        depth += 1
    residue = starts.copy()
    numerator = np.zeros_like(residue)
    for _ in range(depth + 8):
        trit, residue = divmod(3 * residue, p)
        numerator = 3 * numerator + (trit == 1)
    lows = np.full(cells * stride, 3**(depth+8), dtype=np.int64)
    highs = np.zeros_like(lows)
    np.minimum.at(lows, groups, numerator)
    np.maximum.at(highs, groups, numerator)
    center_min = lows.reshape(-1, 3)[complete, 1]
    edge_max = highs.reshape(-1, 3)[complete, ::2].max(axis=1)
    assert np.all(2*(center_min - edge_max) >= 3**8 + 1)
    print("p, stride, orbit, complete triples, possible triples",
          p, stride, size, turns, cells*stride//3)


def timing():
    # Sum a whole family of translations on an exact rational grid.
    p, h = 257, 128
    x = Fraction(1, p)

    def direct():
        return sum(masked(x + Fraction(i, h)) for i in range(h))

    def collapsed():
        return Fraction(h - chi(h), 6) + chi(h)*masked(h*x)

    expected = direct()
    assert collapsed() == expected
    times = {direct: [], collapsed: []}
    for attempt in range(6):
        for method in (times if attempt % 2 else reversed(times)):
            repeats = 1 if method == direct else h
            start = process_time()
            for _ in range(repeats):
                value = method()
            times[method].append((process_time() - start) / repeats)
            assert value == expected
    raw, reduced = (median(times[method]) for method in (direct, collapsed))
    print("128 translates, direct and reduced microseconds, ratio", raw*1e6, reduced*1e6, raw/reduced)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the arithmetic checks")
    ctx.threads = 1
    checks()
    canonical_samples()
    for m, d in [(8, 1), (10, 13), (12, 37), (13, 35), (14, 7), (16, 1)]:
        for stride in (1, 2, 5):
            if 1 + (d << m) >= 72 * d*d * stride:
                orbit(m, d, stride)
    assert 7 * 2**9 > 3456 and M - 353 - 9 == 332_192_448
    timing()
