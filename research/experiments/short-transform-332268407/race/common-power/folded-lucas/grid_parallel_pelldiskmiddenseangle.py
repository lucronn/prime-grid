"""Disjoint rational rotations within the dense grid's low T^5 contribution."""

from collections import Counter
from math import gcd, isqrt
from time import process_time

from flint import ctx, nmod_poly

from grid_parallel_pelldiskmiddense import (
    DEGREE,
    SIZE,
    Q,
    R,
    Z,
    tail_from_remainder,
    word_from_poly,
)

LIMIT = 1 << 16
LAST_ROOT = isqrt(1 + 30 * (SIZE - 1))


def valuation(n):
    assert n != 0
    return (n & -n).bit_length() - 1


def rotations(bound):
    """Visit primitive first-quadrant centers with positive odd first leg."""
    for u in range(2, isqrt(bound) + 1):
        top = min(u - 1, isqrt(bound - u * u))
        for v in range(1, top + 1):
            if (u + v) % 2 and gcd(u, v) == 1:
                yield u * u - v * v, 2 * u * v, u * u + v * v


def records(q, bound):
    """Return each contributing center, signed root and valuation once."""
    m = q // 2
    assert q % 4 == 0 and (2 * bound**2).bit_length() <= m
    for a, b, d in rotations(bound):
        if gcd(d, 30) != 1:
            continue
        unit = pow(2, m, 5 * d)
        root = -b * pow(a * unit, -1, d) % d
        first = (root + LAST_ROOT) % d - LAST_ROOT
        for r in range(first, LAST_ROOT + 1, d):
            if r * r % 30 != 1:
                continue
            real, rem = divmod(a - b * unit * r, d)
            assert rem == 0 and real % 5 in (1, 4)
            imag, rem = divmod(b + a * unit * r, d)
            assert rem == 0 and imag % 5 in (1, 4)
            sign = 1 if (real + imag) % 5 == 0 else -1
            product = b * (3 * b + 4 * sign * a)
            assert abs(product).bit_length() <= m
            depth = valuation(product) - 3
            assert 2 <= depth < q // 4 + 8
            yield a, b, d, r, depth


def direct_pair(real, imag):
    """Recover the two T inputs directly, fixing both signs modulo ten."""
    if real % 5 == 1:
        real = -real
    if imag % 5 == 4:
        imag = -imag
    x, y = real + 2 * imag, real - imag // 2
    assert x % 10 == y % 10 == 1
    left, rem = divmod(x * x - 1, 40)
    assert rem == 0
    right, rem = divmod(y * y - 1, 40)
    assert rem == 0 and valuation(left) == valuation(4 * right)
    return valuation(left)


def reduced():
    """Independent direct search through short integer legs and all square labels."""
    q = 44
    bound = 128
    roots = [r for r in range(-LAST_ROOT, LAST_ROOT + 1) if r * r % 30 == 1]
    direct = set()
    points = set()
    centers = set()
    for d in range(3, bound + 1, 2):
        for b in range(4, d, 4):
            a = isqrt(d * d - b * b)
            if a * a + b * b != d * d or gcd(a, b) != 1:
                continue
            centers.add((a, b, d))
            for r in roots:
                t = r << (q // 2)
                real, rem = divmod(a - b * t, d)
                if rem:
                    continue
                imag, rem = divmod(b + a * t, d)
                assert rem == 0 and real * real + imag * imag == 1 + t * t
                points.add((abs(real), abs(imag)))
                direct.add((a, b, d, r, direct_pair(real, imag)))
    assert centers == set(rotations(bound))
    assert len(points) == len(direct) and direct == set(records(q, bound))
    print("Reduced centers, distinct points", len(centers), len(direct))


def check_record(a, b, d, r, depth):
    """Rebuild the actual two signed coordinates modulo a sufficient small period."""
    period = 5 << (depth + 5)
    t = r * pow(2, Q // 2, d * period)
    real, rem = divmod(a - b * t, d)
    assert rem == 0
    imag, rem = divmod(b + a * t, d)
    assert rem == 0 and (1 + t * t) % d == 0
    assert direct_pair(real % period, imag % period) == depth


def aggregate(counts):
    """Compare direct reduction by R with the reciprocal impulse recurrence."""
    residue = nmod_poly([], 2)
    reciprocal = R.reverse()
    state = nmod_poly([], 2)
    start = SIZE - DEGREE
    for j, count in counts.items():
        if count % 2:
            assert j < start
            residue += Z.pow_mod(j, R)
            state += Z.pow_mod(start - j, reciprocal)
    expected = word_from_poly(tail_from_remainder(residue, SIZE))
    initial = word_from_poly(R.inverse_series_trunc(DEGREE))
    tail = 0
    for i in range(DEGREE):
        tail |= ((word_from_poly(state) & initial).bit_count() % 2) << i
        state = state * Z % reciprocal
    assert tail == expected
    print(
        "Pairs, labels, odd labels, remainder, tail",
        sum(counts.values()),
        len(counts),
        sum(v % 2 for v in counts.values()),
        format(word_from_poly(residue), "054x"),
        format(tail, "054x"),
    )
    return tail


def prize():
    assert (2 * LIMIT**2).bit_length() <= Q // 2
    assert (7 * LIMIT**2).bit_length() <= Q // 2
    assert 1 + 30 * (SIZE - 1) > 1 << 30
    assert LAST_ROOT * LAST_ROOT < 1 + 30 * (SIZE - DEGREE)
    # The last 216 formal impulse vectors are triangular with unit diagonal.
    for i in range(DEGREE):
        basis = Z.pow_mod(SIZE - DEGREE + i, R)
        vector = word_from_poly(tail_from_remainder(basis, SIZE))
        assert valuation(vector) == i
    histogram = Counter()
    all_low = Counter()
    two = Counter()
    for a, b, d, r, depth in records(Q, LIMIT):
        check_record(a, b, d, r, depth)
        j = (r * r - 1) // 30
        histogram[depth] += 1
        all_low[j] += 1
        if depth == 2:
            two[j] += 1
    centers = sum(1 for _ in rotations(LIMIT))
    assert centers == 10_428
    assert (all_low[0], two[0]) == (3, 2)
    assert (sum(all_low.values()), sum(two.values())) == (16_699, 8999)
    print("Centers, valuation histogram", centers, sorted(histogram.items()))
    aggregate(two)
    aggregate(all_low)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    reduced()
    prize()
    print("CPU seconds", process_time() - start)
