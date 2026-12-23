"""One additive read with an arbitrary proposal, checked using exact probabilities."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from math import ceil, comb, prod
from random import Random
from time import process_time

C = 15_202_085
FIXED = 9_156_169
MU = C * Fraction(110, 10**9)
SECOND = Fraction(13, 10) * MU**2
EXTRA = C * Fraction(7644, 10**13)
P3 = (3 * MU - SECOND) / 3
P4 = (SECOND - 2 * MU) / 4
# Primes, total marks, probability. Place the extra mark at X = 4.
LAW = ((0, 0, 1 - P3 - P4), (3, 3, P3), (4, 4, P4 - EXTRA), (4, 5, EXTRA))


def check_law():
    assert all(prob > 0 for _, _, prob in LAW)
    assert sum(prob for _, _, prob in LAW) == 1
    assert sum(prob * x for x, _, prob in LAW) == MU
    assert sum(prob * (t - x) for x, t, prob in LAW) == EXTRA
    assert sum(prob * x * (x - 1) for x, _, prob in LAW) == SECOND


def charges(count, m):
    """Full observation success and charges for failing to return a sampled mark."""
    remaining = count - m
    assert remaining >= 5 and m >= 5
    ideal = Fraction(0)
    beta = [Fraction(0)] * 6
    for x, t, probability in LAW:
        if not t:
            continue
        scale = probability * Fraction(x, t) / comb(count, t)
        ideal += scale * (comb(count, t) - comb(remaining - 1, t))
        for k in range(1, t + 1):
            choices = comb(m, k) * comb(remaining, t - k)
            outside = Fraction(t - k, remaining)
            beta[k] += scale * choices * (1 - outside)
    assert beta[5] == EXTRA * Fraction(4, 5) * Fraction(comb(m, 5), comb(count, 5))
    assert all(beta[k] >= beta[5] * comb(5, k) for k in range(1, 5))
    return ideal, beta


def ceiling(count, m, answers):
    ideal, beta = charges(count, m)
    missing = max(0, comb(m, 5) - answers)
    return ideal - beta[5] * Fraction(missing, comb(m, 5))


def target():
    ideal, beta = charges(C, FIXED)
    required = (1 - (ideal - Fraction(1, 2)) / beta[5]) * comb(FIXED, 5)
    assert 2**108 < required < 2**109
    print("Minimum answers at the fixed budget", ceil(required))
    print(
        "Fixed budget loss margins",
        [float(beta[k] - beta[5] * comb(5, k)) for k in range(1, 5)],
    )
    print("Bits, ceiling at fixed budget, last excluded m, ceilings at m and m+1")
    for bits, last in (
        (104, 9_185_724),
        (105, 9_183_854),
        (106, 9_180_117),
        (107, 9_172_660),
        (108, 9_157_805),
    ):
        answers = 1 << bits
        base = ceiling(C, FIXED, answers)
        low = ceiling(C, last, answers)
        high = ceiling(C, last + 1, answers)
        assert base < low < Fraction(1, 2) <= high
        print(bits, float(base), last, float(low), float(high))


def outcomes(count, m, tags, moduli):
    """Enumerate every mask, then optimize each response over all possible labels."""
    codes = {}
    scores = defaultdict(lambda: [Fraction(0)] * count)
    for k in range(m + 1):
        for group in combinations(range(m), k):
            codes[frozenset(group)] = tuple(
                sum(tags[j][i] for j in group) % modulus
                for i, modulus in enumerate(moduli)
            )
    for x, t, probability in LAW:
        if not t:
            continue
        credit = probability * Fraction(x, t) / comb(count, t)
        for marks in combinations(range(count), t):
            code = codes[frozenset(j for j in marks if j < m)]
            for j in marks:
                scores[code][j] += credit
    assert len(set(codes.values())) <= prod(moduli)
    return codes, scores


def replay_decoder(count, m, tags, moduli, codes, scores, decode):
    """Test actual repeated subtraction and every inequality for one frozen decoder."""
    bad = [Fraction(0)]
    for k in range(1, 6):
        failures = sum(
            decode[code] not in group
            for group, code in codes.items()
            if len(group) == k
        )
        bad.append(Fraction(failures, comb(m, k)))
    recovered = set()
    for group, code in codes.items():
        if len(group) != 5:
            continue
        left = group
        cursor = code
        while left and decode[cursor] in left:
            j = decode[cursor]
            left = left - {j}
            cursor = tuple(
                (a - b) % mod for a, b, mod in zip(cursor, tags[j], moduli, strict=True)
            )
            assert cursor == codes[left]
        if not left:
            assert code not in recovered
            recovered.add(code)
    failures = sum(bad[k] * comb(5, k) for k in range(1, 6))
    assert 1 - failures <= Fraction(len(recovered), comb(m, 5))
    ideal, beta = charges(count, m)
    actual = sum(row[decode[code]] for code, row in scores.items())
    after_losses = ideal - sum(beta[k] * bad[k] for k in range(1, 6))
    assert actual <= after_losses <= ceiling(count, m, len(set(codes.values())))
    return actual


def controls():
    count, m = 13, 8
    rng = Random(20261219)
    cases = 0
    mix = Fraction(0)
    for moduli in ((2, 2, 2, 2), (13,), (5, 7), (6,)):
        zero = (0,) * len(moduli)
        for active in (0, 6, m):
            tags = [tuple(rng.randrange(p) for p in moduli) for _ in range(active)]
            tags.extend([zero] * (m - active))
            rng.shuffle(tags)
            codes, scores = outcomes(count, m, tags, moduli)
            best = {
                key: max(range(count), key=row.__getitem__)
                for key, row in scores.items()
            }
            decoders = (
                best,
                {**best, zero: count - 1},
                {key: rng.randrange(count) for key in scores},
                {key: m for key in scores},
            )
            for decode in decoders:
                mix += replay_decoder(count, m, tags, moduli, codes, scores, decode)
                cases += 1
    assert mix / cases <= ceiling(count, m, 35)
    print("Enumerated decoders, uniform mixture success", cases, float(mix / cases))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    start = process_time()
    check_law()
    target()
    controls()
    print("CPU seconds", process_time() - start)
