"""Independent checks of the 22 adaptive parity reply upper bound."""

from fractions import Fraction
from itertools import product
from math import comb


SCALE = 10**35
N = 2**22
M = 6_664_809


def bounded_power(base, exponent, upper=False):
    """Round every multiplication and the base in the requested direction."""
    rounding = SCALE - 1 if upper else 0
    initial = base.denominator - 1 if upper else 0
    factor = (base.numerator * SCALE + initial) // base.denominator
    result = SCALE
    while exponent:
        if exponent & 1:
            result = (result * factor + rounding) // SCALE
        factor = (factor * factor + rounding) // SCALE
        exponent //= 2
    return result


def ceiling(value):
    units = (value.numerator * 10**15 + value.denominator - 1) // value.denominator
    return f"{units // 10**15}.{units % 10**15:015d}"


def physical():
    u = Fraction(154190, 10**9)
    square = M * Fraction("1.919270195e-11")
    nominal = Fraction("1.781072417990197") * 32 / 333_192_839
    cases = [("nominal", nominal), (".99", nominal * 99 / 100),
             ("1.2/M", Fraction(6, 5 * M))]
    for rho, p in cases:
        w = p / (1 - p)
        t = M * p
        assert w * N < Fraction(4, 5) and t <= Fraction(6, 5)
        q = 1 - p
        empty = Fraction(bounded_power(q, N), SCALE)
        root = 1 - empty * (1 + comb(N // 2, 2) * w**2)
        miss = empty
        for j in range(22):
            s = 1 << j
            even = (SCALE + bounded_power(1 - 2 * p, s)) // 2
            nonempty = max(0, even - bounded_power(q, s, upper=True))
            miss += Fraction(bounded_power(q, N - s) * nonempty, SCALE**2)
        tv = 2 * t**2 * u / (1 - u)
        original = 3 * Fraction(6, 5)**2 * u / (1 - 2 * u)
        assert 1 - miss < root and tv < original
        assert root + original + square < Fraction(1, 2)
        print("Density, root only, original adjusted", rho,
              ceiling(root), ceiling(root + original + square))
        totals = (1 - miss, tv, square, 1 - miss + tv + square)
        print("All siblings, TV, square, adjusted", *map(ceiling, totals))
        bias = Fraction(bounded_power(1 - 2 * p, N), SCALE)
        achieved = 1 - q * (1 - bias) / (2 * N * p)
        assert achieved <= 1 - miss < achieved + Fraction(1, 500)
        print("Dyadic per 10^15, gap", achieved * 10**15 // 1, ceiling(1 - miss - achieved))


def small_trees():
    # The weight of each of the sixteen possible vectors has denominator 8^4.
    weight = [7**(4 - s.bit_count()) for s in range(16)]
    halves = [[s for s in range(16) if (s & a).bit_count() % 2] for a in range(16)]
    pairs = list(product(range(4), repeat=2))
    best = [0] * 5
    checks = 0
    for branch in halves:
        choices = []
        for side in (branch, [s for s in range(16) if s not in branch]):
            scores = []
            for left, right in pairs:
                optimum = 0
                for test in halves:
                    score = 0
                    for s in side:
                        chosen = left if s in test else right
                        if s & (1 << chosen):
                            score += weight[s]
                    optimum = max(optimum, score)
                scores.append(optimum)
            choices.append(scores)
        for i, first in enumerate(pairs):
            for j, second in enumerate(pairs):
                n = len(set(first + second))
                best[n] = max(best[n], choices[0][i] + choices[1][j])
                checks += 1
    for n in range(1, 5):
        # The largest sibling contains at least n-2 exclusive coordinates.
        missed = 7**n + (7**(n-2) if n == 4 else 0)
        assert best[n] <= 8**4 - missed * 8**(4 - n)
    assert best[4] == 8**4 - 7**4 - 7**2
    assert 8**4 - 7**4 > best[4]
    print("Depth-two optimized cases, maxima in 4096", checks, best[1:])


def gate_controls():
    remainders = events = discrepancies = 0
    for f in range(0, 256, 2):
        values = [(f >> s) & 1 for s in range(8)]
        for s in range(8):
            a = [values[1 << i] for i in range(3) if s & (1 << i)]
            remainder = values[s] - sum(a)
            assert -(len(a) - 1) * sum(a) <= remainder <= comb(a.count(0), 2)
            remainders += 1
    for k in range(3, 9):
        independent = [(k - 1)**(3 - s.bit_count()) for s in range(8)]
        for offset in product(range(2), repeat=3):
            shared = [0] * 8
            for x, y in product(range(k), repeat=2):
                mask = sum(1 << i for i in range(3) if (x + i * y + offset[i]) % k == 0)
                shared[mask] += k
            for f in range(0, 256, 2):
                diff = sum(shared[s] - independent[s] for s in range(8) if f & (1 << s))
                assert abs(diff) <= 4 * 3 * k
                discrepancies += diff != 0
                events += 1
    assert discrepancies
    print("Remainders, events, nonzero differences", remainders, events, discrepancies)


if __name__ == "__main__":
    small_trees()
    gate_controls()
    physical()
