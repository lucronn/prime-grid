"""Boundary chirps for a dense-grid field probe, using short offline controls."""

from collections import defaultdict
from fractions import Fraction
from math import gcd, isqrt
from time import process_time

from flint import arb, ctx

from grid_parallel_pelldiskmiddense import (
    DEGREE,
    SIZE,
    Q,
    R,
    Z,
    field_and_filter,
    word_from_poly,
)
from grid_parallel_pelldiskmiddensecheck import literal


def field_tables():
    """Small control field F_32, alpha^5 = alpha^2 + 1."""
    powers = [1]
    for _ in range(30):
        value = powers[-1] << 1
        powers.append(value if value < 32 else value ^ 37)
    assert sorted(powers) == list(range(1, 32))
    products = [[0] * 32 for _ in range(32)]
    for i, x in enumerate(powers):
        for j, y in enumerate(powers):
            products[x][y] = powers[(i + j) % 31]
    return powers, products


POWER, MUL = field_tables()
ORDER = len(POWER)


def g(x):
    return (x * x - 1) // 24


def residue(epsilon, constant, d):
    """Lift the unique u with g(epsilon+12u)+constant divisible by d."""
    u, modulus = 0, 1
    while modulus < d:
        modulus = min(d, modulus * modulus * 2)
        x = epsilon + 12 * u
        u = (u - (g(x) + constant) * pow(x, -1, modulus)) % modulus
    assert (g(epsilon + 12 * u) + constant) % d == 0
    return u


def domain(q):
    """Intervals of activity for 0<=s<d, and the two boundary terms per branch."""
    width = ORDER + 1
    d = 1 << (q - 2)
    b = ((1 << q) - 16) // 120
    top = 1 + ((1 + 30 * (width - 1)) << q)
    inverse = pow(d, -1, ORDER)
    intervals = []
    edges = []
    pairs = 0
    rows = 0
    for y in range(1, isqrt(top // 12) + 1, 2):
        if y % 5 not in (1, 4):
            continue
        rows += 1
        limit = isqrt((top - 12 * y * y) // 5)
        constant = (y * y - 1) // 10 - b
        for epsilon in (1, 5, 7, 11):
            length = (limit + 12 - epsilon) // 12
            assert 0 <= length < d
            if not length:
                continue
            pairs += length
            u = residue(epsilon, constant, d)
            for hit in (u, u + d):
                left = max(0, hit - length + 1)
                right = min(d, hit + 1)
                if left < right:
                    frequency = (epsilon + 12 * hit) % ORDER
                    intervals.append((left, right, frequency))
            for t in (0, length):
                location = (u - t) % d
                x = epsilon + 12 * (location + t)
                phase = (g(x) + constant) * inverse % ORDER
                edges.append((location, x % ORDER, phase))
    assert sum(hi - lo for lo, hi, _ in intervals) == pairs
    assert 6 * pairs < 5 * ORDER * d
    assert len(edges) <= 8 * rows
    return d, rows, intervals, edges


def empty_channel(intervals, d):
    """Bisect the frequency and shift axes by interval counts, with multiplicity."""
    first, last = 0, ORDER
    while last - first > 1:
        middle = (first + last) // 2
        covered = sum(hi - lo for lo, hi, f in intervals if first <= f < middle)
        if covered < d * (middle - first):
            last = middle
        else:
            first = middle
    left, right = 0, d
    while right - left > 1:
        middle = (left + right) // 2
        covered = sum(
            max(0, min(middle, hi) - max(left, lo))
            for lo, hi, f in intervals
            if f == first
        )
        if covered < middle - left:
            right = middle
        else:
            left = middle
    assert all(f != first or not lo <= left < hi for lo, hi, f in intervals)
    return left, first


def boundary_probe(d, edges, s, f):
    """Recover the field value at zero from endpoint differences and one empty mode."""
    full = [0] * ORDER
    part = [0] * ORDER
    for location, x, phase in edges:
        full[x] ^= POWER[phase]
        if location < s:
            part[x] ^= POWER[phase]
    denominator = numerator = prior = 0
    for t in range(ORDER):
        quadratic = 6 * d * t * t
        complete = partial = 0
        for x in range(ORDER):
            weight = POWER[(quadratic + x * t) % ORDER]
            complete ^= MUL[weight][full[x]]
            partial ^= MUL[weight][part[x]]
        kernel = POWER[(-quadratic - f * t) % ORDER]
        denominator ^= kernel
        numerator ^= MUL[kernel][prior ^ partial]
        prior ^= complete
    exponent = f * f * pow(24 * d, -1, ORDER) % ORDER
    assert prior == 0 and denominator == POWER[exponent]
    return MUL[numerator][POWER[-exponent]]


def local_order(terms, d):
    """Valuation in w of sum_i terms[i]*(1+w)^i over the binary extension."""
    terms = {i: value for i, value in terms.items() if value}
    if not terms:
        return d
    valuation = 0
    while d > 1:
        d //= 2
        low = defaultdict(int)
        upper = {}
        for i, value in terms.items():
            low[i % d] ^= value
            if i >= d:
                upper[i - d] = value
        terms = {i: value for i, value in low.items() if value}
        if not terms:
            valuation += d
            terms = upper
    return valuation


def derivative_rank(d, edges):
    """Cyclic shift rank of the first differences via a complete quadratic sum."""
    rank = 0
    inverse = pow(24 * d, -1, ORDER)
    for frequency in range(ORDER):
        coefficients = defaultdict(int)
        for r, x, phase in edges:
            exponent = phase + frequency * r - (x + d * frequency) ** 2 * inverse
            coefficients[r] ^= POWER[exponent % ORDER]
        rank += d - local_order(coefficients, d)
    return rank


def small_period(d, edges):
    """Independently expand the difference period and all Hasse coefficients."""
    values = [0] * (d * ORDER)
    for r, x, phase in edges:
        for t in range(ORDER):
            values[r + d * t] ^= POWER[(phase + x * t + 6 * d * t * t) % ORDER]
    half = d // 2
    folded = [0] * (half * ORDER)
    inverse = pow(d, -1, ORDER)
    for r, x, phase in edges:
        for t in range(ORDER):
            location = r % half + half * t
            delta = location - r
            exponent = phase + delta * (x + 6 * delta) * inverse
            folded[location] ^= POWER[exponent % ORDER]
    assert folded == [values[i] ^ values[i + len(folded)] for i in range(len(folded))]
    rank = 0
    for frequency in range(ORDER):
        terms = [0] * d
        for i, value in enumerate(values):
            terms[i % d] ^= MUL[value][POWER[frequency * i % ORDER]]
        step = 1
        while step < d:
            for base in range(0, d, 2 * step):
                for i in range(base, base + step):
                    terms[i] ^= terms[i + step]
            step *= 2
        rank += d - next((i for i, value in enumerate(terms) if value), d)
    return rank


def reduced():
    for q in range(8, 25, 4):
        d, rows, intervals, edges = domain(q)
        s, f = empty_channel(intervals, d)
        answer = boundary_probe(d, edges, s, f)
        expected = 0
        for j in range(ORDER + 1):
            if literal(1 + ((1 + 30 * j) << q)):
                expected ^= POWER[j % ORDER]
        assert answer == expected
        rank = derivative_rank(d, edges)
        if q <= 12:
            assert rank == small_period(d, edges)
        assert not answer or rank * 8 * rows >= d
        print(
            "q, rows, empty s/f, probe, rank, period",
            q,
            rows,
            s,
            f,
            answer,
            rank,
            d * ORDER,
        )


def projection_rank():
    """Check the actual degree-216 ring on the isolated folded endpoint."""
    order = SIZE - 1
    assert 6 * pow(2, Q - 2 - 64, order) % order == 12
    assert order == 511 * 262_657 and pow(2, 27, 262_657) == 1
    assert pow(2, 9, 262_657) != 1
    raw = 12 * pow(2, -64, order) % order
    pivots = {}
    for t in range(225):
        left = Z.pow_mod(12 * t * t, R)
        right = Z.pow_mod(12 * (t + 511) ** 2, R)
        unscaled = Z.pow_mod(raw * t * t, R) + Z.pow_mod(raw * (t + 511) ** 2, R)
        assert unscaled.pow_mod(1 << 64, R) == left + right
        value = word_from_poly(left + right)
        while value:
            pivot = value.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = value
                break
            value ^= pivots[pivot]
    assert len(pivots) == DEGREE == 216
    print("Isolated endpoint difference rank", len(pivots))


def target():
    """Check all target constants with short integers."""
    field = field_and_filter()
    alpha = field.gen()
    order = SIZE - 1
    full = [i for i in range(1, 16, 2) if gcd(order, i) == 1]
    assert full == [1, 3, 5, 9, 11, 13, 15]
    assert gcd(order, 6) == 1 and (alpha**7) ** (order // 7) == 1
    assert Q % 4 == 0 and Q // 2 - 17 == 166_096_389
    # Area bound, using m>=18. The additive term is at most one after division by D.
    upper = Fraction(44, 1617) * (2 + 30 * order) + 1
    assert 6 * upper < 5 * order
    print("Primitive probes, upper occupied fraction", full, float(upper / order))
    # Divide the clipped count by E = D / 2^64. The error is <2^(83-m).
    assert Q // 2 > 103
    ctx.prec = 240
    area = (1 << 64) * arb.pi() * (1 + 30 * order) / (15 * arb(60).sqrt())
    part = area - area.floor()
    assert arb(2773) / 10000 < part < arb(2774) / 10000
    assert [
        g(e + 12 * r) % 4 for e, r in zip((1, 5, 7, 11), (2, 3, 0, 1), strict=True)
    ] == [2] * 4
    print("Scaled main term fractional part", part)
    projection_rank()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    target()
    reduced()
    print("CPU seconds", process_time() - start)
