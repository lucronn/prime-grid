"""Bounds and arithmetic controls for the five-field octet radix."""

from collections import Counter
from fractions import Fraction
from math import prod
from random import Random

import numpy as np

from gfn_aligned_carry import paired
from gfn_aligned_octet_supply import N, SHIFT, axes, bounds, fields, limits
from gfn_dither import SCALE, SPLIT, TABLE, UNIT, center, dot, nearest, projection, shift, square, value
from gfn_pair_envelope import GUARD, R, montgomery


FIXED = fields()[:6]
T = prod(FIXED)
BASE = 1 << 60
RADIUS = 16384
ERROR = Fraction(119, 10**11)


def word_limit(q):
    return (q * R + q * q) // (2 * R)


def errors(denominators, q):
    """Exact upper integers for each field's contribution, in denominator units."""
    residues = denominators % q
    distance = np.minimum(residues, q - residues)
    return (distance * word_limit(q) + q - 1) // q


def choose(grid=axes, live_rows=None):
    left, right = grid()
    denominators = BASE + R * np.arange(-RADIUS, RADIUS + 1, dtype=np.int64)
    fixed = sum(errors(denominators, q) for q in FIXED)
    order = np.argsort(fixed, kind="stable")[:128]
    denominators, fixed = denominators[order], fixed[order]
    varying = {q for axis in (left, right) for _, group in axis for q in group}
    cost = {q: errors(denominators, q) for q in varying}
    worst_right = np.maximum.reduce([cost[a] + cost[b] for _, (a, b) in right])
    common = fixed + worst_right
    totals = np.array([common + cost[a] + cost[b] + cost[c] for _, (a, b, c) in left])
    choices = np.argmin(totals, axis=1)
    chosen = [int(denominators[column]) for column in choices]
    certificates = [(Fraction(int(totals[i, col]), chosen[i]), i)
                    for i, col in enumerate(choices)]
    worst, row = max(certificates)
    print("Denominators used, worst row, normalized error", len(set(chosen)), row, float(worst))
    print("Best fixed field offset, fixed and worst right costs",
          (int(denominators[0]) - BASE) // R, int(fixed[0]), int(worst_right[0]))
    assert worst < ERROR
    if live_rows is not None:
        _, row = max(item for item in certificates if live_rows >> item[1] & 1)
    return chosen, row


def ranges(grid=axes):
    low, high = bounds()
    assert T >= 10953 * SHIFT**2 * high and T < 13199 * SHIFT**2 * low
    left, right = grid()
    weak = min(q for axis in (left, right) for _, group in axis for q in group)
    strong = min(q for _, group in left for q in group[:2])
    assert weak <= strong <= min(FIXED)
    largest = FIXED[0]
    term = word_limit(largest)
    mass = 11 * term + 7
    bmin, bmax = BASE - RADIUS * R, BASE + RADIUS * R
    assert nearest(bmax, weak) < R // 2
    assert nearest(bmax, strong) + term < R // 2
    assert 4 * nearest(bmax, strong)**2 < 1 << 63
    assert 2 * term < R // 2 and 6 * term**2 < 1 << 63
    assert term + (UNIT // 2 + 1) < R // 2
    assert 6 * (largest // 2)**2 < 1 << 63
    assert term + largest // 2 < R // 2
    # The slope is paired on the first two large S fields and all six T
    # fields. The other three S fields use scalar products.
    top = 11 * Fraction(R + largest, 2 * R) * bmax + mass
    assert top + (1 << 59) < 1 << 63
    drift = ERROR + Fraction(top * RADIUS * R, bmin * BASE)
    assert drift + GUARD < Fraction(1, 2)
    assert top + (1 << 59) < 8 * BASE and 7 * (bmax >> 32) < R // 2
    vmax = (1 << 59) + 7 * RADIUS * R
    slope = (vmax + (1 << 28)) >> 29
    factor = nearest((3 * 13199) << 76, bmin)
    assert slope < R // 2 and slope * factor < 1 << 63 and factor < R
    assert 1000 * (slope << 29) < 501 * bmin
    assert Fraction(3 * 13199, SHIFT * low - 1) < Fraction(1, 10**10)
    error = (3 * 13199 * (ERROR + Fraction(1 << 28, bmin))
             + Fraction(501 * bmax, 1000 << 77) + Fraction(1, UNIT)
             + Fraction(5 * term, 2 * SCALE) + Fraction(1, 10**10))
    assert error < Fraction(4, TABLE)
    # Only the five S entries have fractional projections. Their high words
    # fit 30 bits. The rounded remainder term and draw are exact shifts.
    subtotal = (5 * term * (UNIT // 2 + 1) + UNIT // 2 + UNIT
                + ((slope * factor) >> 17) + 5 * term + 1)
    assert subtotal < 1 << 63 and 5 * term * SPLIT < 1 << 63
    small = subtotal // UNIT + 1
    full = small + nearest(3 * (6 * term + 7), SHIFT)
    assert full < R // 2
    assert 3 * (6 * term + 7) < 1 << 34
    # Common upper bound covers either form of the shortened row.
    maxrow = mass * (largest // 2) + full
    z = maxrow // R + largest // 2 + 1
    assert maxrow < 1 << 63 and z < R // 2
    assert (term + z) * largest // 2 + z < 1 << 63
    assert (term + z) + Fraction(2 * z, weak) < R
    print("Weakest field, lift bias, packed slope, factor, error",
          weak, float(drift), slope, factor, float(error))
    print("Short correction, full correction, numerator, reduced word",
          small, full, maxrow, z)


class FiveField:
    def __init__(self, group, denominator, multiplier):
        self.fields = group + FIXED
        self.s = prod(group)
        self.base = self.s * SHIFT
        self.a = multiplier
        self.q = self.s * T
        self.b = denominator
        self.cofactors = [self.q // q for q in self.fields] + [self.q]
        self.weights = [center(R**6 * pow(m * (N // 8), -1, q), q)
                        for q, m in zip(self.fields, self.cofactors[:-1], strict=True)]
        self.scale = [(N // 8) * pow(R, -5, q) % q for q in self.fields]
        self.high = [nearest(denominator, q) for q in self.fields]
        self.factor = nearest((self.a * self.q) << 76, denominator * self.base**2)
        self.whole = [nearest(self.a * m, self.base) for m in self.cofactors]
        fractions = [projection(center(self.a * m, self.base), self.base)
                     for m in self.cofactors]
        assert fractions[5:] == [(self.a * (UNIT // SHIFT), 0)] * 7
        self.high_frac, self.low_frac = map(list, zip(*fractions[:5], strict=True))
        self.full = [[center(a, q) for a in self.whole] for q in self.fields]
        self.diagonal = [center(self.a * (T // q) * pow(SHIFT, -1, q), q)
                         for q in FIXED]
        self.short = [row[:5] + [(q - 1) // SHIFT]
                      for row, q in zip(self.full[5:], FIXED, strict=True)]
        self.raw = [center(self.a * m * pow(R, -1, q), q)
                    for m, q in zip(self.cofactors[:-1], self.fields, strict=True)]
        self.previous = [center(d * pow(R, -1, q), q)
                         for d, q in zip(self.diagonal, FIXED, strict=True)]

    def lift(self, c, mask):
        words = []
        for j, q in enumerate(self.fields):
            word = c * self.scale[j] % q
            if mask >> j & 1:
                word -= q
            t = montgomery(word * self.weights[j], q)
            assert abs(t) <= word_limit(q)
            words.append(t)
        top = dot(self.high, words)
        h = (top + (1 << 59)) >> 60
        words.append(-h)
        assert dot(words, self.cofactors) == c
        return words, (top - h * self.b + (1 << 28)) >> 29

    def quotient(self, words, slope, draw, tally):
        carry, delta = divmod(self.a * sum(words[5:]) + 256, SHIFT)
        delta -= 256
        current = words[:5]
        high = (dot(current, self.high_frac) + delta * (UNIT // SHIFT)
                + ((slope * self.factor) >> 17) + (draw << 14))
        small = (high + (dot(current, self.low_frac) >> 24)) >> 30
        full = small + carry
        exact = dot(self.whole, words) + full
        sparse = current + [delta]
        regular = [montgomery(paired(words, row) + full, q)
                   for row, q in zip(self.full, self.fields, strict=True)]
        restored = regular[:5]
        result = regular[:5]
        for i, q in enumerate(FIXED):
            short = paired(sparse, self.short[i]) + small
            field = montgomery(short + self.diagonal[i] * words[5 + i], q)
            assert (field - regular[i + 5]) % q == 0
            restored.append(field)
            result.append(montgomery(short, q))
            tally["damaged delta"] += delta != 0
            assert (short - delta * ((q - 1) // SHIFT)
                    + self.diagonal[i] * words[5 + i] - exact) % q != 0 or delta == 0
        for q, z in zip(self.fields, regular, strict=True):
            assert (R * z - exact) % q == 0
        return exact, restored, result

    def step(self, coefficients, masks, draws, tally):
        assert max(map(abs, coefficients)) <= self.q * GUARD
        lifts = [self.lift(c, m) for c, m in zip(coefficients, masks, strict=True)]
        prior = shift([s for _, s in lifts])
        outputs = [self.quotient(words, s, u, tally)
                   for (words, _), s, u in zip(lifts, prior, draws, strict=True)]
        digits = []
        for i, ((words, _), (z, regular, short)) in enumerate(zip(lifts, outputs, strict=True)):
            sign = 1 if i else -1
            prev, old, compressed = outputs[i - 1]
            previous_words = lifts[i - 1][0]
            x = coefficients[i]
            previous = sign * coefficients[i - 1]
            denominator = self.base**2 * TABLE
            target = self.a * (x * self.base + previous) * TABLE + draws[i] * self.base**2
            residual = (target - z * denominator) * TABLE
            assert -4 * denominator < residual < (TABLE + 4) * denominator
            digit = self.a * x - self.base * z + sign * prev
            assert abs(digit) <= self.base
            digits.append(digit)
            for j, q in enumerate(self.fields):
                cancel = center(-self.base, q)
                standard = montgomery(words[j] * self.raw[j] + cancel * regular[j]
                                      + sign * old[j], q)
                if j < 5:
                    term = words[j] * self.raw[j]
                    predecessor = compressed[j]
                else:
                    term = 0
                    extra = previous_words[j] * self.previous[j - 5]
                    predecessor = compressed[j] + extra
                    tally["missing diagonal"] += extra % q != 0
                    assert (digit - (cancel * short[j] + sign * compressed[j]) * R) % q != 0 or extra % q == 0
                alternate = montgomery(term + cancel * short[j] + sign * predecessor, q)
                assert -q < standard < q and -q < alternate < q
                assert (standard * R**2 - digit) % q == (alternate * R**2 - digit) % q == 0
                if not i:
                    tally["wrong wrap"] += (digit - (term + cancel * short[j] + predecessor) * R) % q != 0
                tally["outputs"] += 1
        return digits


def examples(chosen, worst):
    left, right = axes()
    xs = [v for v, _ in left]
    spans = [limits(xs, y) for y, _ in right]
    first = min((xs[i] * y, i, k) for k, ((y, _), (i, _)) in enumerate(zip(right, spans, strict=True)))
    last = max((xs[j - 1] * y, j - 1, k) for k, ((y, _), (_, j)) in enumerate(zip(right, spans, strict=True)))
    weak = min((min(pair), spans[k][0], k) for k, (_, pair) in enumerate(right))
    bad = next((0, worst, k) for k, (i, j) in enumerate(spans) if i <= worst < j)
    for _, i, k in (first, last, bad, weak):
        x, triple = left[i]
        y, pair = right[k]
        low, high = bounds()
        assert low <= x * y <= high
        yield triple + pair, chosen[i]


def replay(chosen, worst):
    rng = Random(20261221911)
    tally = Counter()
    for group, denominator in examples(chosen, worst):
        plans = {a: FiveField(group, denominator, a) for a in (1, 3)}
        print("S, denominator offset", prod(group), (denominator - BASE) // R)
        for plan in plans.values():
            limit = int(GUARD * plan.q)
            data = [0, limit, -limit] + [rng.randint(-limit, limit) for _ in range(128)]
            for mask in ([0] * len(data), [2047] * len(data), [rng.getrandbits(11) for _ in data]):
                for draw in (4, TABLE - 4):
                    plan.step(data, mask, [draw] * len(data), tally)
                    tally["guarded"] += len(data)
        for length in (4, 16):
            c = plans[1].base
            for digits in ([-1] + [0] * (length - 1), [c // 2] * length,
                           [rng.randrange(-c // 2, c // 2) for _ in range(length)]):
                target = value(digits, c)
                draws = [8 * rng.randrange(8192) + 4 for _ in digits]
                for a in (1, 3, 3, 1) * 2:
                    digits = plans[a].step(square(digits), [rng.getrandbits(11) for _ in digits],
                                           draws, tally)
                    target = a * target**2 % (c**length + 1)
                    assert value(digits, c) == target
                    tally["steps"] += 1
    assert all(tally[key] for key in ("wrong wrap", "missing diagonal", "damaged delta"))
    print("Checks", dict(tally))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    ranges()
    replay(*choose())
