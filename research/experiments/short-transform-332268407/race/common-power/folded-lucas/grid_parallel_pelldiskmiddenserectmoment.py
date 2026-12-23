"""Prime counts from a quadratic expression in the second, third and sixth roots."""

from fractions import Fraction
from itertools import pairwise, product
from math import prod
from random import Random
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz, nmod_poly

from grid_parallel_pelldiskmiddenserectangle import SIDE, A, B

LIVE = 6_494_721
NODES = [2**i * 3**j for i, j in product(range(3), repeat=2)]
FACTORS = {
    8192: (381, 488, 832, 3, 1273, 5184, 0, 2368),
    59049: (32887, 24194, 36175, 1458, 52380, 0, 56376, 42849),
}


def bilinear(y, z, w, a, b):
    return w - b * y - a * z + a * b


def quadratic(y, z, w, modulus):
    c, a, other_a, b, other_b, r, s, u = FACTORS[modulus]
    left = bilinear(y, z, w, a, b)
    right = bilinear(y, z, w, other_a, other_b)
    return (c * left * right + r * y + s * z + u * w) % modulus


def count(residues):
    binary = residues[8192] * pow(3, -1, 8192) % 8192
    ternary = residues[59049] * pow(16, -1, 59049) % 59049
    assert binary % 16 == ternary % 3 == 0
    a, b = binary // 16, ternary // 3
    return a + 512 * ((b - a) * pow(512, -1, 3**9) % 3**9)


def polynomial(roots):
    coeffs = [1]
    for root in roots:
        coeffs = [u - root * v for u, v in zip([0] + coeffs, coeffs + [0])]
    return coeffs


def factor_check():
    assert prod(NODES) == 6**9 > LIVE
    coeffs = [48 * prod(Fraction(y, y - x) for y in NODES if y != x) for x in NODES]
    for modulus, (c, a, other_a, b, other_b, r, s, u) in FACTORS.items():
        target = [
            q.numerator * pow(q.denominator, -1, modulus) % modulus for q in coeffs
        ]
        left, right = polynomial([a, other_a]), polynomial([b, other_b])
        actual = [c * x * y for x in left for y in right]
        actual[1] += s
        actual[3] += r
        actual[4] += u
        assert [z % modulus for z in actual] == target
        print("Modulus and coefficient matrix by rows", modulus, target)


def ambiguity():
    first = polynomial([1, 2, 3, 6])
    assert first == [36, -72, 47, -12, 1] and sum(first) == 0
    assert sum(max(c, 0) for c in first) == 84
    for p, node, bits in ((2, 4, 13), (3, 9, 10)):
        modulus = p ** (bits - 1)
        raw = polynomial(x for x in NODES if x != node)
        coeffs = [(p * c + modulus // 2) % modulus - modulus // 2 for c in raw]
        coeffs[1] -= sum(coeffs)
        mass = sum(max(c, 0) for c in coeffs)
        assert mass < LIVE and sum(coeffs) == 0
        assert coeffs[0] % p**9 != 0
        assert all(
            sum(c * x**k for k, c in enumerate(coeffs)) % modulus == 0 for x in NODES
        )
        print("One fewer digit, prime base, mass, count difference", p, mass, coeffs[0])


def samples():
    rng = Random(20261220)
    cases = [0, 1, 2, 511, 512, 19682, 19683, LIVE - 1, LIVE]
    cases.extend(rng.randrange(LIVE + 1) for _ in range(100))
    for target in cases:
        cuts = sorted(
            [0, LIVE - target] + [rng.randrange(LIVE - target + 1) for _ in range(12)]
        )
        hist = {0: target}
        for lo, hi in pairwise(cuts):
            k = rng.randrange(1, 13_844_896)
            hist[k] = hist.get(k, 0) + hi - lo
        assert sum(hist.values()) == LIVE
        residues = {
            m: sum(
                size * quadratic(pow(2, k, m), pow(3, k, m), pow(6, k, m), m)
                for k, size in hist.items()
            )
            % m
            for m in FACTORS
        }
        assert count(residues) == target
    print("Full-width synthetic histograms", len(cases))


def root_lists(n):
    x = np.arange(n, dtype=np.int64)
    square = x * x % n
    cube = square * x % n
    return [x[power == 1].tolist() for power in (square, cube, cube * cube % n)]


def canonical(n, lists):
    generator = next(x for x in lists[2] if (x * x - x + 1) % n == 0)
    points = []
    for d, roots in zip((2, 3, 6), lists):
        group = [pow(generator, 6 * k // d, n) for k in range(d)]
        choose = max if d == 2 else min
        reps = {choose(x * a % n for a in group) for x in roots}
        assert len(reps) * d == len(roots)
        points.append(reps)
    assert len(points[0]) * len(points[1]) == len(points[2])
    assert points[0].isdisjoint(points[2])
    return points


def literal(n, sets, m):
    c, a, other_a, b, other_b, r, s, u = FACTORS[m]
    inverse = pow(n, -1, m)
    values = [
        (int(x in sets[0]), int(x in sets[1]), int(x in sets[2])) for x in range(n)
    ]
    left = [w - b * y - a * z + a * b * inverse for y, z, w in values]
    right = [
        w - other_b * y - other_a * z + other_a * other_b * inverse
        for y, z, w in values
    ]
    adjustment = [(r * y + s * z + u * w) * inverse for y, z, w in values]
    return (
        sum(c * v * w + extra for v, extra in zip(left, adjustment) for w in right) % m
    )


def small():
    labels = [
        1 + (3**b << a)
        for a in range(2, 20, 4)
        for b in range(1, 13, 4)
        if (3**b << a) < 2**20
    ]
    labels.extend(
        [7 * 13, 7 * 13 * 19, 7 * 13 * 19 * 31, 7**2 * 13, 7**2 * 13**2, 13**2 * 19]
    )
    rows = []
    visits = 0
    start = process_time()
    for n in labels:
        sets = canonical(n, root_lists(n))
        visits += n
        rows.append(tuple(map(len, sets)))
    elapsed = process_time() - start
    start = process_time()
    truth = [int(fmpz(n).is_prime()) for n in labels]
    print(
        "Labels, visits, primes, enumeration and FLINT CPU ms",
        len(labels),
        visits,
        sum(truth),
        1000 * elapsed,
        1000 * (process_time() - start),
    )
    data = [{m: quadratic(*row, m) for m in FACTORS} for row in rows]
    assert [count(v) for v in data] == truth
    tested = 0
    for n, terms in zip(labels, data):
        if n < 220:
            sets = canonical(n, root_lists(n))
            assert all(literal(n, sets, m) == terms[m] for m in FACTORS)
            tested += 1
    rng = Random(20261221)
    for _ in range(300):
        mask = rng.randrange(1 << len(labels))
        ids = [i for i in range(len(labels)) if mask >> i & 1]
        residues = {m: sum(data[i][m] for i in ids) % m for m in FACTORS}
        assert count(residues) == sum(truth[i] for i in ids)
    print("Literal pair sums at both moduli, masks", tested, 300)


def spectral():
    for powers in ((13,), (7, 13), (49, 13), (7, 13, 19)):
        n = prod(powers)
        roots = root_lists(n)
        square, _, reps = canonical(n, roots)
        diagonal = square | reps
        outputs = []
        for points in (roots[2], reps, diagonal):
            coeffs = [0] * n
            for i in points:
                coeffs[i] = 1
            f = nmod_poly(coeffs, 2)
            g = nmod_poly([1] + [0] * (n - 1) + [1], 2)
            outputs.append(n - f.gcd(g).degree())
        assert outputs[0] == prod(q - 1 for q in powers)
        assert 6 * outputs[1] >= outputs[0]
        assert len(diagonal) * outputs[2] >= n
        print("Period, all, canonical and diagonal modes", n, *outputs)


def bounds():
    ln2 = arb(2).log()
    log3 = arb(3).log() / ln2
    assert A + B * log3 > 332_192_812
    assert A + 4 * (SIDE - 1) + (B + 4 * (SIDE - 1)) * log3 < 332_277_507
    k = 332_277_508 // 24
    high = arb(1) / 2**24 + (1 + arb(6) * k / 2**24).log() / 6
    assert high < arb("0.30")
    assert LIVE * 7 > 60 * 2**19
    assert 4 * (SIDE - 1) * (1 + log3) < 84694
    assert 332_192_812 * (1 - (1 + log3) / 24) > 296_413_396
    assert LIVE > 2**22 and 2 * 84694 < 296_413_395
    print("Prime reciprocal upper bound, recurrence log2 above", high, 332_192_812 + 19)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    start = process_time()
    ctx.prec = 100
    ctx.threads = 1
    factor_check()
    ambiguity()
    samples()
    small()
    spectral()
    bounds()
    print("Replay CPU seconds", process_time() - start)
