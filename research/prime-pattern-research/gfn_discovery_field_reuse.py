"""Deterministic obstructions to same-plane reuse across the binary parity carry."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt, prod
from random import Random

from flint import nmod_mat

from gfn_discovery_ordinary import plan as second
from gfn_discovery_parity_check import (
    BLOCK, GUARD, LOW, N, R, RATIO, field_bounds, nonsquare, recover,
)
from gfn_discovery_parity_kernel import plan as first
from gfn_dither import center, shift, square, value


MAX_SUPPORT = 1_500_000


def dense_bounds(lower, largest, minimum_q, error):
    # The nearest even multiple is within q of sqrt(2*S).
    distance = Fraction(largest, isqrt(lower))
    excess = 3 * distance + distance**2
    radius = 64 * N
    assert 2 * radius < minimum_q
    assert (2 + excess) * radius < lower
    margin = Fraction(4, 65536) - error - 3 * radius * excess - Fraction(3 * (3 * radius + 65), LOW)
    assert margin > Fraction(3, 10**6)
    assert 64 * (2 + excess) < lower

    for d in range(344, 663, 2):
        t = 2 * (isqrt(d) // 2 + 1)
        ratio = Fraction(t * t, d)
        assert 1 + 2 * error < ratio <= Fraction(123, 100) and t < d
        assert ratio * MAX_SUPPORT < GUARD * RATIO * d
        assert 3 * ratio * MAX_SUPPORT + 1 <= 5_535_001 < minimum_q // 2
    # Weight j in the ternary cube has binomial(n,j)*2^j vectors.
    assert 2 * (N + 1) // 3 <= MAX_SUPPORT
    bits_one = ((17**N - 1) // 2).bit_length()
    bits_all = ((3**N - 1) // (2 * (N + 1))).bit_length()
    print("Dense excess, margin, minimum bits single and all S",
          float(excess), float(margin), bits_one, bits_all)


def uniform():
    variable, fixed, words = field_bounds()
    assert len(variable) == 58 and len(fixed) == 6 and N == 2**21
    primes = variable + fixed
    assert all((q - 1) % (2 * N) for q in fixed)
    assert min(primes) > 4000 and max(map(nonsquare, primes)) <= 13
    # field_bounds certifies that the six-word mass is below R and |level| <= 13.
    error = Fraction(R, 2 * BLOCK**2) + Fraction(13, 2 * BLOCK)
    error += Fraction(3 * prod(fixed), LOW * (LOW - 1))
    lower = LOW // 662
    over = Fraction(2 * max(primes), isqrt(lower))
    # m <= sqrt(t*S)+2q for t=1 or 2. Use 2*sqrt(2) < 3.
    excess = 3 * over + over**2
    assert 2 * (2 + excess) < 5
    assert 2 * (2 + excess) < lower
    margin = Fraction(4, 65536) - error - 6 * excess - Fraction(3 * 70, LOW)
    assert margin > Fraction(53, 10**6)
    assert 2 < GUARD * RATIO
    assert 1 < Fraction((344 - 2)**2, 344)
    assert 6 * 662 + 1 < 4000
    print("Uniform excess, projection cap, remaining draw margin",
          float(excess), float(error), float(margin))
    dense_bounds(lower, max(primes), min(primes), error)
    return words


def patterns(n):
    """Zero and n independent sparse squares, including a negative endpoint."""
    yield [0] * n, [0] * n
    for j in range(n // 2):
        p, s = [0] * n, [0] * n
        p[j] = s[2 * j] = 1
        yield p.copy(), s.copy()
        p[j + 1] = 1
        s[2 * j + 1] = 2
        if 2 * j + 2 == n:
            s[0] = -1
        else:
            s[2 * j + 2] = 1
        yield p, s


def dense_patterns(n, limit, rng):
    for p in ([limit] * n, [(-1)**i * limit for i in range(n)],
              [rng.randint(-limit, limit) for _ in range(n)]):
        yield p, square(p)


def run_class(plan, words, rng, n, draws, a, observed, target, counts, dense=False):
    base, s = plan.radix, plan.s
    primes = [row[0] for row in plan.fields]
    if target:
        q = primes[observed[0]]
        if dense:
            m = 2 * q * ((isqrt(2 * s) + q) // (2 * q))
            assert target == 2 and abs(m**2 - 2 * s) < s // 10**12
        else:
            m = 2 * q * (isqrt(target * s) // (2 * q) + 1)
            assert target * s < m**2 and m**2 - target * s < s // 10**12
    else:
        t = 2 * (isqrt(plan.d) // 2 + 1) if dense else plan.d - 2
        m = t * s
    assert 0 < m < base and m % 2 == 0
    rows = {j: [] for j in observed}
    fixtures = dense_patterns(n, 8 if target else 1, rng) if dense else patterns(n)
    for p, shape in fixtures:
        x = [m * v for v in p]
        assert max(map(abs, x)) < base
        coefficients = [m * m * v for v in shape]
        assert coefficients == square(x) and max(map(abs, coefficients)) <= GUARD * s * plan.t
        assert all((v & 1) == 0 for v in x + coefficients)
        image = [[center(v * scale, q) for v in x] for q, _, _, scale in plan.fields]
        inverse = recover(coefficients, image, plan.fields, words, rng, counts)
        for j in observed:
            assert not any(image[j]) and not any(row[j] for row in inverse)
        transport = [plan.transport(row, 0, counts) for row in inverse]
        projected = plan.project(transport, coefficients, draws, a, counts)
        digits, parity, emitted = plan.emit(projected, a, counts)
        h = [row[3] for row in projected]
        assert value(digits, base) == a * plan.d * value(x, base)**2 % (base**n + 1)
        if target:
            b = [(c - row[0]) // s for c, row in zip(coefficients, transport, strict=True)]
            assert max(map(abs, b)) < (3 * 64 * n + 65 if dense else 70)
            assert [a * v + w for v, w in zip(b, h, strict=True)] == [a * target * v for v in shape]
            expected = [a * plan.d * (m * m - target * s) * v + a * target * w
                        for v, w in zip(shape, shift(shape), strict=True)]
            if target == 2:
                assert not any(parity)
        else:
            assert not any(row[0] for row in transport)
            exact = [t**2 * s * v for v in shift(shape)]
            assert [row[0] for row in projected] == exact
            assert all(abs(w * base - a * v) < base and (w != 0) == (v != 0)
                       for w, v in zip(h, exact, strict=True))
            assert max(map(abs, h)) < (5_535_001 if dense else 4000)
            expected = [a * v - base * w + z for v, w, z in zip(exact, h, shift(h), strict=True)]
            assert all((e - z) % s == 0 for e, z in zip(expected, shift(h), strict=True))
        assert digits == expected
        if dense:
            counts["dense squares"] += 1
            continue
        counts["squares"] += 1
        counts["negative endpoint"] += shape[0] < 0
        for j in observed:
            if any(shape):
                rows[j].append(emitted[j])
            else:
                assert not any(emitted[j])
    if dense:
        return
    for j in observed:
        assert nmod_mat(rows[j], primes[j]).rank() == n
        counts["rank single" if target else "rank all S"] += 1


def classes(plan):
    # Exhaust the two alphabets on a short negacyclic ring.
    n = 4
    q = plan.fixed[0]
    base = plan.radix
    assert pow(base, n, q) != q - 1
    outputs = set()
    for p in product(range(-8, 9), repeat=n):
        shape = square(p)
        outputs.add(tuple((w - base * v) % q for v, w in zip(shape, shift(shape), strict=True)))
    assert len(outputs) == (17**n + 1) // 2
    print("Single-field sign classes", len(outputs))
    t = 2 * (isqrt(plan.d) // 2 + 1)
    for draw, a in product((4, 65532), (1, 3)):
        outputs.clear()
        for p in product(range(-1, 2), repeat=n):
            h = [(65536 * a * t**2 * v + draw * plan.d) // (65536 * plan.d)
                 for v in shift(square(p))]
            outputs.add(tuple(shift(h)))
        assert len(outputs) == (3**n + 1) // 2
    print("All-S sign classes at both extremes", len(outputs))


def singular():
    n, q, base = 8, 17, 3
    assert pow(base, n, q) == q - 1
    rows = []
    for _, shape in patterns(n):
        row = [base * v - w for v, w in zip(shape, shift(shape), strict=True)]
        assert sum(v * base**i for i, v in enumerate(row)) % q == 0
        rows.append(row)
    assert nmod_mat(rows, q).rank() == n - 1
    print("Nonunit control rank", n - 1, "of", n)


def main():
    words = uniform()
    singular()
    classes(first())
    rng = Random(20261223349)
    counts = Counter()
    for plan, n in product((first(), second()), (8, 16)):
        assert 344 <= plan.d <= 662
        assert all(pow(plan.radix, n, q) != q - 1 for q, *_ in plan.fields)
        mixed = [4 + 8 * rng.randrange(8192) for _ in range(n)]
        for draws, a in product(([4] * n, [65532] * n, mixed), (1, 3)):
            for j, target in product(range(11), (1, 2)):
                run_class(plan, words, rng, n, draws, a, (j,), target, counts)
            run_class(plan, words, rng, n, draws, a, tuple(range(5)), 0, counts)
            for j in range(11):
                run_class(plan, words, rng, n, draws, a, (j,), 2, counts, dense=True)
            run_class(plan, words, rng, n, draws, a, tuple(range(5)), 0, counts, dense=True)
    assert counts["negative endpoint"] == 552 and counts["rank single"] == 528
    assert counts["rank all S"] == 120 and counts["squares"] == 7176
    assert counts["dense squares"] == 864
    print("Checks", dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with checks enabled")
    main()
