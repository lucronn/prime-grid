"""Signed circle filters, orthogonal residue increments and direct box checks."""

import resource
from collections import Counter
from fractions import Fraction
from math import isqrt, lcm, prod
from random import Random

from grid_inspector_union import ARCHIVE, VARIABLE, fixed


def full_scale():
    # The normalized box has side n = 16 B^2 V^2. Bound its half a.
    assert 4 * (2 ** min(ARCHIVE) - len(ARCHIVE)) ** 2 > 3 * 4 ** min(ARCHIVE)
    log_a = 3 + 2 * sum(ARCHIVE)
    cap = log_a - 1
    top = 12 + 4 * (sum(ARCHIVE) + prod(VARIABLE).bit_length())
    assert fixed(17) == 14 and all(p % 17 == 1 and p > top for p in VARIABLE)
    assert (1 + (8 * 14) ** 4) % 17 == 5
    assert len(set(VARIABLE)) == 27 and min(VARIABLE) > 2**2220
    # All prime divisors exceed 2^5, so tau(N) < N^(1/5).
    assert top == 332_436_920
    assert 1 + cap < 2**28
    # a > 3/4 * 2^log_a, cover sum <= 2^cap, leaving > 2^(cap-1).
    mass = 2 * (cap - 1) - (cap + 28)
    assert cap == 166_096_406 and mass == 166_096_376 and top // 5 < mass - 1
    assert 2 * 82_589_933 < cap
    assert 4 * 41_524_101 <= cap
    assert 2 * (96 + 83_048_107) <= cap
    print(
        "Cover cap, squared alias exponent, log2 count bound", cap, mass - 1, top // 5
    )


def signed_grid():
    # Reduced B=1, three variables 3,5,7. Full histograms give the
    # unrotated sum without replacing the counts by a scaling formula.
    table = [1] + [(7 * i) % 13 - 6 for i in range(1, 16)]
    ratio_set = set()
    counts = []
    for b in (1, 3, 5, 7, 15, 21, 35, 105):
        n = 16 * b * b
        xs = Counter()
        exact = 0
        for u in range(-n // 2, n // 2):
            f = u + 4 * u * u
            xs[f % 16] += 1
            t = n * n - f
            exact += isqrt(t) ** 2 == t
        ys = Counter((v * v - n * n) % 16 for v in range(1, n + 1))
        score = sum(
            x * y * table[(i + j) % 16] for i, x in xs.items() for j, y in ys.items()
        )
        if b == 1:
            base = score
            assert base != 0
        assert score == base * b**4
        counts.append(exact)
        ratio_set.add(Fraction(exact, b**4))
    assert counts == [2, 1, 2, 1, 2, 4, 2, 2] and len(ratio_set) == 8
    print("Reduced exact counts, signed empty score", counts, base)


def local_increment(n, q, p):
    def probability(m):
        hits = sum(
            (u + 4 * u * u + v * v - n * n) % m == 0 for u in range(m) for v in range(m)
        )
        return Fraction(hits, m * m)

    current = probability(q)
    previous = probability(q // p)
    assert current >= Fraction(p - 1, p * q)
    return [(d % q == 0) / current - (d % (q // p) == 0) / previous for d in range(q)]


def reproducer(n, periods):
    # Enumerate all prime powers by direct divisibility on these small controls.
    period = lcm(*periods)
    increments = {}
    for p in range(2, period + 1):
        if period % p or any(p % j == 0 for j in range(2, p)):
            continue
        q = p
        while period % q == 0:
            increments[q] = (p, local_increment(n, q, p))
            q *= p
    support = [d for d in range(1, period + 1) if any(q % d == 0 for q in periods)]
    weights = [Fraction(0)] * period
    for d in support:
        factors = [q for q, (p, _) in increments.items() if d % q == 0 and d % (p * q)]
        assert prod(factors) == d
        for z in range(period):
            weights[z] += prod(increments[q][1][z % q] for q in factors)
    return weights


def box_weights(a, cover):
    weights = [1] * (a - sum(m - 1 for m in cover))
    total = len(weights)
    for m in cover:
        out = [0] * (len(weights) + m - 1)
        for i, count in enumerate(weights):
            for j in range(m):
                out[i + j] += count
        weights = out
        total *= m
    assert sum(weights) == total and len(weights) == a
    return weights, total


def check_box(b, periods, cover, expected):
    n = 16 * b * b
    a = n // 2
    assert all(any(m % lcm(q, r) == 0 for m in cover) for q in periods for r in periods)
    weights, total = box_weights(a, cover)
    width = a - sum(m - 1 for m in cover)
    assert max(weights) * width <= total
    witness = reproducer(n, periods)
    period = len(witness)
    residue = Counter()
    weighted = Counter()
    outside = Counter()
    exact = 0
    for u in range(period):
        for v in range(period):
            residue[(u + 4 * u * u + v * v - n * n) % period] += 1
    for i, x in enumerate(weights):
        for j, y in enumerate(weights):
            u, v = i - a, j + 1
            d = u + 4 * u * u + v * v - n * n
            weighted[d % period] += x * y
            if d:
                outside[d % period] += 1
            else:
                exact += 1
    assert exact == expected

    def mean(table):
        return (
            sum((count * table[d] for d, count in residue.items()), Fraction(0))
            / period**2
        )

    norm = witness[0]
    assert mean([z * z for z in witness]) == norm
    for q in periods:
        for t in range(q):
            assert mean([z if d % q == t else 0 for d, z in enumerate(witness)]) == (
                t == 0
            )
    rng = Random(b)
    filters = [[z / norm for z in witness]]
    for _ in range(10):
        row = [1] * period
        for q in periods:
            values = [0] + [rng.randrange(-4, 5) for _ in range(q - 1)]
            row = [s + values[d % q] for d, s in enumerate(row)]
        filters.append(row)
    for filt in filters:
        squared = [Fraction(z) ** 2 for z in filt]
        moment = mean(squared)
        assert moment * norm >= 1
        assert sum(v * squared[d] for d, v in weighted.items()) == moment * total**2
        alias = sum(c * squared[d] for d, c in outside.items())
        assert (alias + exact) * norm >= width**2
    assert mean([z * z for z in filters[0]]) * norm == 1
    print(
        "B, periods, cover, norm, width, shell", b, periods, cover, norm, width, exact
    )


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (5, 6))
    full_scale()
    signed_grid()
    check_box(3, (4, 6, 9), (12, 18, 36), 0)
    check_box(4, (5, 17), (85,), 0)
    check_box(5, (5, 6, 7), (30, 35, 42), 0)
    check_box(9, (4, 9, 11), (36, 44, 99), 1)
