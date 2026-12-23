"""Small integer checks for the pooled index and its Jacobi signs."""

from itertools import combinations
from math import comb, factorial, gcd, prod
from time import process_time


def jacobi(a, n):
    assert n > 0 and n % 2 == 1
    a %= n
    sign = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                sign = -sign
        if a % 4 == n % 4 == 3:
            sign = -sign
        a, n = n % a, a
    return sign if n == 1 else 0


def s(i):
    return 3073 + 6 * i


def k(i):
    return 29 * s(i)**2


def label(i, exponent):
    return 1 + (k(i) << exponent)


def derivative(x, indices):
    value, slope = 1, 0
    for i in indices:
        value, slope = value * (x - i), slope * (x - i) + value
    return slope


def reduce_common_equation(c, indices, modulus):
    """Return the two coefficients of (-6w)^r G modulo F in the basis 1,X."""
    inverse = pow(36 * c, -1, modulus)
    x2_const = -(1 + c * 3073**2) * inverse % modulus
    x2_linear = -12 * 3073 * c * inverse % modulus

    def multiply(row, constant, slope):
        u, v = row
        return ((u * constant + v * slope * x2_const) % modulus,
                (u * slope + v * constant + v * slope * x2_linear) % modulus)

    row = (1, 0)
    for i in indices:
        row = multiply(row, -i, 1)
    for _ in indices:
        row = multiply(row, -6 * c * 3073, -36 * c)
    return row


def packed_index(exponent, indices, size, shifts):
    c = 29 << exponent
    labels = {i: label(i, exponent) for i in indices}
    modulus = prod(labels.values())
    assert all(0 <= i < size for i in indices)
    assert gcd(modulus, factorial(size)) == 1
    a, b = 0, 1
    for i in labels:
        a, b = a + s(i) * b, b - c * s(i) * a
    assert b * b + c * a * a == modulus
    assert all((a - s(i) * b) % n == 0 for i, n in labels.items())
    expected = ((b + a * c * 3073) % modulus, 6 * a * c % modulus)
    assert reduce_common_equation(c, indices, modulus) == expected

    content = gcd(a, b)
    shared = [gcd(x, y) for x, y in combinations(labels.values(), 2)]
    assert prod(shared) == content
    assert (gcd(b, modulus) == 1) == (content == 1)
    a //= content
    b //= content
    reduced = modulus // content**2
    assert b * b + c * a * a == reduced
    assert gcd(b, reduced) == 1
    assert jacobi(a, reduced) == 1
    assert jacobi(b, reduced) == jacobi(-1, content)
    index = (a * pow(b, -1, reduced) - 3073) * pow(6, -1, reduced) % reduced
    pieces = {i: n // gcd(n, content) for i, n in labels.items()}
    assert prod(pieces.values()) == reduced
    assert all(gcd(x, y) == 1 for x, y in combinations(pieces.values(), 2))
    crt = 0
    for i, n in pieces.items():
        part = reduced // n
        crt += i * part * pow(part, -1, n)
    assert crt % reduced == index
    assert label(index, exponent) % reduced == 0
    assert prod(index - i for i in indices) % reduced == 0

    derivative_sign = prod(jacobi(derivative(i, indices), n) for i, n in labels.items())
    assert derivative_sign == 1
    if content == 1:
        assert jacobi(derivative(index, indices), modulus) == 1
        assert jacobi(12 * c * s(index), modulus) == (-1)**len(indices)
    for shift in shifts:
        shifted = label(shift, exponent)
        value = prod(shift - i for i in indices)
        sign = prod(jacobi(i - shift, n) for i, n in labels.items())
        common = prod(gcd(i - shift, n) for i, n in labels.items())
        assert jacobi(value, shifted) == sign
        assert gcd(value, shifted) == common
        if content == 1:
            assert jacobi(index - shift, modulus) == sign
            assert gcd(index - shift, modulus) == common
    return content, gcd(content, reduced), index


def clean_controls():
    checked = queries = 0
    for exponent in (9, 35, 127):
        for indices in combinations(range(9), 4):
            shifts = [-3, -1, 2, 7, 16]
            content, _, _ = packed_index(exponent, indices, 9, shifts)
            assert content == 1
            checked += 1
            queries += len(shifts)
        content, _, _ = packed_index(exponent, (1, 4, 7), 9, [1, -7, 13])
        assert content == 1
    print("Four-label controls, shift checks, extra odd-size subsets", checked, queries, 3)


def overlap_controls():
    for exponent, indices, expected, leftover in [
        (7, (15, 55), 67, 1),
        (7, (15, 55, 62), 67 * 107, 1),
        (25, (14, 39), 101, 101),
    ]:
        shifts = [-1, indices[0], indices[-1] + leftover, indices[0] + expected]
        content, residual, index = packed_index(exponent, indices, 64, shifts)
        assert (content, residual) == (expected, leftover)
        if residual > 1:
            assert index % residual == 14
            assert all(label(i, exponent) % residual == 0 for i in indices)
            assert label(14, exponent) % residual**2 == 0
            assert label(14, exponent) % residual**3 != 0
            assert label(39, exponent) % residual**2 != 0
        print("Overlap, indices, content, residual shared part", indices, content, residual)


def newton(values):
    """Integer-valued polynomial in the binomial basis by forward differences."""
    coefficients = []
    while values:
        coefficients.append(values[0])
        values = [y - x for x, y in zip(values, values[1:])]
    return coefficients


def controls_for_height():
    size, exponent = 9, 511
    checked = 0
    for multiplicity in range(3):
        rows = []
        for i in range(size):
            row = [i - 5, i**2 + 3, 7 - 2 * i]
            for _ in range(multiplicity):
                row = [x + k(i) * y for x, y in zip(row + [0], [0] + row)]
            rows.append(row)
        coefficients = [newton(list(column)) for column in zip(*rows)]
        height = sum(abs(a) for column in coefficients for a in column)
        degree = len(coefficients) - 1
        assert size + 63 * degree + height.bit_length() < exponent + 28
        for i in range(size):
            n = label(i, exponent)
            row = [sum(a * comb(i, u) for u, a in enumerate(column))
                   for column in coefficients]
            assert row == rows[i]
            value = sum(a << (exponent * v) for v, a in enumerate(row))
            residual = sum((-1)**v * k(i)**(degree - v) * a for v, a in enumerate(row))
            assert abs(residual) < n
            assert (k(i)**degree * value - residual) % n == 0
            assert gcd(n, residual) == gcd(n, value)
            assert jacobi(residual, n) == jacobi(value, n)
            assert (residual == 0) == (multiplicity > 0)
            quotient, remainder = divmod(value, n**multiplicity)
            assert remainder == 0 and quotient % n
            checked += 1

    # A proper prime factor survives in a nonzero residual at a reduced exponent.
    n = label(185, 295)
    assert gcd(n, n + 185 + 6) == gcd(n, k(185) * (185 + 6)) == 191
    bound = (1 << 26) - 1 + 63 * 4_200_000 + 480_000
    assert bound == 332_188_863 < 332_192_807 + 28
    print("Newton controls, proper divisor, target log bound", checked, 191, bound)


if __name__ == "__main__":
    start = process_time()
    clean_controls()
    overlap_controls()
    controls_for_height()
    print("CPU seconds", round(process_time() - start, 6))
