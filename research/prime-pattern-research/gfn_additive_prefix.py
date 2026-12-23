"""Check the phase projections for separated additive power prefixes."""

from itertools import product
from math import comb

from flint import arb, ctx

from gfn_trinomial import insert


def valuation_sum(n):
    """Sum of the low bits of 1,...,n by exact 2-adic valuation."""
    total = 0
    step = 1
    while step <= n:
        total += step * ((n + step) // (2 * step))
        step *= 2
    return total


def phase_rank(q, stride):
    lo, hi = 0, q
    while hi > lo + 1:
        mid = (lo + hi) // 2
        if stride * valuation_sum(mid) < q:
            lo = mid
        else:
            hi = mid
    # The multiples with exact low bit step are step times successive odd numbers.
    result = (lo + 1) * q
    step = 1
    while step <= lo:
        count = (lo + step) // (2 * step)
        result -= stride * step * (count * (lo + 1) - step * count**2)
        step *= 2
    return lo, valuation_sum(lo), valuation_sum(hi), result


def projected(q, b, c, parity):
    slopes = range(q) if parity is None else range(parity, q, 2)
    return sum(1 << (row * q + (b + h * c) % q) for row, h in enumerate(slopes))


def reflected_numerator(q, b, c, numerator, power):
    """Clear the denominators of the original and conjugate logarithmic derivatives."""
    # Work in U,V, folding T^q to one only after both substitutions.
    support = set(numerator)
    while power:
        step = power & -power
        support = multiply(support, step)
        power -= step
    width = 2 * q + 1
    result = 0
    for i, j in support:
        exponent = (i * b + j * c) % q
        for di, dj in ((q, q), (q, 0), (0, q)):
            column = (i + di) * width + j + dj
            result ^= 1 << (column * q + exponent)
            reflected = (2 * q - i - di) * width + 2 * q - j - dj
            result ^= 1 << (reflected * q + (-exponent) % q)
    return result


def multiply(terms, step):
    result = set(terms)
    for i, j in terms:
        result.symmetric_difference_update(((i + step, j), (i, j + step)))
    return result


def signed_pair(first, second):
    """Form U d/dU of (F1 F2 - (1+U+V)^2)/2 over the integers."""
    powers = ((0, 0), (1, 0), (0, 1))
    coefficients = {}
    for i, x in enumerate((1, *first)):
        for j, y in enumerate((1, *second)):
            a, b = powers[i]
            c, d = powers[j]
            term = (a + c, b + d)
            coefficients[term] = coefficients.get(term, 0) + x * y - 1
    assert all(value % 2 == 0 for value in coefficients.values())
    return {(i, j) for (i, j), value in coefficients.items() if i * (value // 2) % 2}


def rank(rows):
    basis = {}
    for row in rows:
        insert(row, basis)
    return len(basis)


def direct(q, kind):
    # kind = first on odd-even, first on odd-odd, or second on two signed variants.
    columns = list(product(range(q), repeat=2))
    stride = 2 if kind == "second" else 1
    baseline = phase_rank(q, stride)[-1]
    selected = [(b, c) for b, c in columns if b + stride * valuation_sum(c) < q]
    assert len(selected) == baseline
    maps = {}
    original = {}
    correct = []
    plain = []
    for b, c in columns:
        if kind == "odd-odd":
            phase = (-b % q, (c - b) % q)
            terms = {(1, 0), (0, 1)}
        else:
            phase = (b, c)
            terms = {(1, 0)}
        cases = (0, 1) if kind == "second" else (None,)
        for part, parity in enumerate(cases):
            if kind == "second":
                terms = signed_pair((1, 1), (-1, -1) if parity == 0 else (1, -1))
            key = (part, b, c)
            maps[key] = projected(q, *phase, parity) << (part * q**2)
            original[key] = reflected_numerator(q, b, c, terms, q - stride)
            if phase[0] + stride * valuation_sum(phase[1]) < q:
                correct.append(original[key])
            if b + stride * valuation_sum(c) < q:
                plain.append(original[key])
    joint = [original[key] << (2 * q**2) | maps[key] for key in maps]
    dimensions = rank(maps.values()), rank(original.values()), rank(joint), rank(correct)
    assert dimensions == (len(cases) * baseline,) * 4, (kind, q, dimensions)
    if q >= 4 and kind != "second":
        assert rank(original[0, b, c] for b, c in product(range(2), repeat=2)) == 4
        corners = [original[0, b, c] for b, c in product((0, q // 2), repeat=2)]
        assert rank(corners) < 4
    print("Order, type, projected, reflected, joint, basis, untransformed", q, kind, *dimensions, rank(plain))


def bounds():
    a = 2**24
    q = a // 2
    first = phase_rank(q, 1)
    second = phase_rank(q // 2, 2)
    per_pair = first[-1] + 2 * second[-1]
    assert first == (819199, 8372224, 8404992, 3543616454656)
    assert second == (229375, 2080768, 2113536, 490163142656)
    print("Primary, secondary pivots and ranks", first, second)
    print("Signed per edge, five vertices", per_pair, 10 * per_pair)
    # Any collection of at most 2^22 vertices, at most A^2 phases per edge.
    vertices = 2**22
    terms = comb(vertices, 2) * a**2
    width = 2 * (vertices - 1) * a**2
    assert terms < 2**91 and width < 2**71
    assert 2**79 - 1 > 2 * width
    assert arb(4)**9 / 5**9 > arb(1) / 8
    # rad(d)<2^39 gives u+1<2^64. Even the closest final checkpoint has
    # exponent <= M / 2^(L/2+12) and relative degree > M / 2^27.
    slack = q // 2 + 12
    assert 64 + 1 + 91 + 27 < slack
    min_bits = 29 * q - 372
    assert min_bits // 4 - 1 >= 79
    min_vertices = (min_bits - 1) // 80 + 1
    max_vertices = (333192839 - 1) // 80 + 1
    assert max_vertices < vertices
    print("Dense prefix bounds and guaranteed count", min_vertices, max_vertices,
          comb(min_vertices, 2) * per_pair)
    print("Substitution width, terms, endpoint slack", width, terms, slack)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    for x, y in product(product((1, -1), repeat=2), repeat=2):
        pair = signed_pair(x, y)
        assert pair == signed_pair(x, (1, 1)) ^ signed_pair((1, 1), y)
    assert signed_pair((1, 1), (-1, -1)) == {(1, 0)}
    assert signed_pair((1, 1), (1, -1)) == {(1, 1)}
    for q in (2, 4, 8, 16):
        for kind in ("odd-even", "odd-odd", "second"):
            direct(q, kind)
    with ctx.workprec(128):
        bounds()
