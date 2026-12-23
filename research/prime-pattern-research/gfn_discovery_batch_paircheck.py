"""Check the per-slot-pair bound for simultaneous short-fraction admissions."""

from fractions import Fraction
from itertools import product
from math import comb, isqrt

CLASSES = range(8)
SLOTS = 199
ROWS = 3_600_000
BLOCKS = 1_855
GOOD = 5_391_575_620
YEAR = 31_557_600
PRICE = Fraction(".00648008869930816857")
BUDGET = YEAR // PRICE
SCALE = 10**25


def directed_caps(digits):
    """Compute all class weights in units of one mark, using scaled heights."""
    loss = 500 + 1585 * max(digits)
    heights = [128 * loss + (52_000 - loss) * (128 >> r) for r in CLASSES]
    weights = {}
    for r, s in product(CLASSES, repeat=2):
        even = odd = 0
        for d in digits:
            numerator = 2 * heights[r] + abs(d) * 1585 * 128 + heights[s]
            capacity = numerator // (39_590 * 128)
            if d % 2:
                odd += capacity
            else:
                even += capacity
        if s == 7:
            weights[r, s] = 7 * (even + odd) + max(even, odd)
        else:
            weights[r, s] = (1 + s) * (even + odd)
    return weights


def certificate(digits, double_alpha, corner):
    h = len(digits)
    cap = directed_caps(digits)
    overlap = {(r, s): cap[r, s] + cap[s, r] for r, s in cap}
    assert max(overlap.values()) == double_alpha
    # This first potential alone is in half-mark units.
    single = (double_alpha - 2*h, 2*h, 2*h, 0, 0, 0, 0, 0)
    pair = dict.fromkeys(cap, 0)
    pair[0, 0] = corner
    for t in (1, 2):
        pair[0, t] = pair[t, 0] = h
    for r, x in product(CLASSES, repeat=2):
        assert 2 * cap[r, x] <= double_alpha + single[r] - single[x]
    # One changed slot suffices by symmetry. Same-class replacements count.
    for r, s, x in product(CLASSES, repeat=3):
        assert overlap[x, s] <= double_alpha + pair[r, s] - pair[x, s]
    failures = 0
    for r, s, x, y in product(CLASSES, repeat=4):
        weight = overlap[x, y] + cap[r, y] + cap[s, x]
        failures += weight > 2 * double_alpha
        assert weight <= 2 * double_alpha + pair[r, s] - pair[x, y]
    assert failures
    assert overlap[0, 7] == double_alpha
    print("Digits, two-slot failures without potential", tuple(digits), failures)
    return double_alpha * (SLOTS - 1) + Fraction(double_alpha, 2) + h


def upward(x):
    return Fraction(-(-x * SCALE // 1), SCALE)


def exp_upper(x):
    """Round up the Taylor sum and a geometric majorant of its tail."""
    assert 0 <= x < 1
    term = total = Fraction(1)
    for j in range(1, 17):
        term = term * x / j
        total += term
    return upward(total + term * x / (17 - x))


def sqrt_upper(x):
    return Fraction(isqrt(x * SCALE**2 // 1) + 1, SCALE)


def probability_upper(count, density):
    """Rational upper enclosure of the one-GiB separate-message ceiling."""
    population = 3_129_803
    cutoff = 13 * 2**56
    exposure = Fraction(".11846039550956") + Fraction(1, 2 * (2**55 - 1))
    u = upward(Fraction("1.781072417990198") * 79 * density * exp_upper(exposure) / 332_192_807)
    log_two = Fraction(".693147180559946")
    # log(2) = 2 atanh(1/3). Bound the tail by a geometric series.
    partial = sum(Fraction(2, (2*i + 1) * 3**(2*i + 1)) for i in range(16))
    assert partial + Fraction(2 * 9, 8 * 33 * 3**33) < log_two
    # Odd inclusion-exclusion upper bound on 1-(1-u)**count.
    result = Fraction(256, cutoff - 1)
    for r in range(1, 14):
        weight = 13*r
        divergence = weight * 2**33 * log_two / (cutoff - weight)
        divergence += Fraction(weight**2, 4 * (cutoff - weight - 1))
        possible = comb(population, r)
        selected = comb(count, r)
        fraction = Fraction(selected, possible)
        drift = min(sqrt_upper(divergence/2),
                    sqrt_upper(2 * fraction * divergence) + 2 * divergence)
        inflation = exp_upper(Fraction(256 * comb(r, 2), cutoff - r - 1))
        if r == 13:
            drift += fraction
        result += (-1)**(r+1) * selected * u**r
        result += possible * u**r * inflation * upward(drift)
    return result


def campaign(charge, marks):
    population = ROWS * BLOCKS
    assert 20 * (GOOD - 1)**14 < population**14 <= 20 * GOOD**14
    assert BUDGET == 4_869_933_339
    paths = (population - GOOD + BUDGET * charge // marks) // BLOCKS
    print("Marks, per-admission cap, one-year paths", marks, charge, paths)

    def required(n):
        total = max(0, GOOD - (ROWS - n) * BLOCKS) * marks
        return -(-total // charge)

    assert required(paths) <= BUDGET < required(paths + 1)
    for density, jobs, half in ((1, 1_562_424, 1_450_424),
                                (Fraction(".99"), 1_578_221, 1_465_113)):
        ceiling = probability_upper(paths, density)
        assert ceiling < Fraction(1, 2)
        assert probability_upper(half - 1, density) < Fraction(1, 2)
        print("Density, upper percent, admissions at quota, years at quota, years at half, ms at half",
              density, -(-10**6 * ceiling // 1) / 10_000,
              required(jobs), round(float(required(jobs) * PRICE / YEAR), 9),
              round(float(required(half) * PRICE / YEAR), 9),
              round(1000 * YEAR / required(half), 9))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable certificate checks")
    for alphabet, twice_alpha, junction, floor in (
            (range(2), 32, 4, 90_000),
            (range(-1, 2), 49, 6, 85_000),
            (range(-2, 3), 81, 12, 74_000)):
        charge = certificate(alphabet, twice_alpha, junction)
        marks = floor + 8 * (len(alphabet) - 2) * SLOTS
        campaign(charge, marks)
