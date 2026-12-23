"""Check dyadic extraction of two universal odd joining states."""

from gfn_theta_join import odd_squares, terms, theta
from gfn_theta_walk import multiply


def block(a, d, limit):
    """Odd multiples of the positive denominators in two signed classes."""
    coefficients = bytearray(limit + 1)
    for residue in (d, 2*a - d):
        for divisor in range(residue, limit + 1, 2*a):
            for index in range(divisor, limit + 1, 2*divisor):
                coefficients[index] ^= 1
    return coefficients


def packed(values):
    data = bytearray((len(values) + 7)//8)
    for i, value in enumerate(values):
        if value:
            data[i//8] |= 1 << (i % 8)
    return int.from_bytes(data, "little")


def half(poly, limit):
    data = poly.to_bytes((limit + 8)//8, "little")
    return packed([data[i//8] >> (i % 8) & 1 for i in range(0, limit + 1, 2)])


def check_first_step():
    limit = 65_536
    mask = (1 << (limit + 1)) - 1
    even_mask = (1 << (limit//2 + 1)) - 1
    numerator = denominator = 1
    delta = odd_squares(1, limit)
    for r in range(2, 9):
        a = 1 << r
        numerator = multiply(numerator, terms(theta(a//2, limit//2)), even_mask)
        denominator = multiply(denominator, terms(2*i for i in theta(a, limit//4)), even_mask)
        lambert = packed(block(a, a - 1, limit))
        first = multiply(delta, lambert, mask)
        result = half(first, limit)
        assert multiply(result, denominator, even_mask) == multiply(
            numerator, odd_squares(a//2, limit//2), even_mask
        )
        squared = bytearray(limit + 1)
        squared[::2] = block(a, a - 1, limit//2)
        cubed = multiply(first, packed(squared), mask)
        third = multiply(cubed, 1 ^ odd_squares(2*a, limit), mask)
        if r == 4:
            assert first >> 128 & 1
        if r == 3:
            assert third >> 32 & 1
        if r <= 7:
            check_span(a, result, 8192)
    print("First halving coefficients", 7*(limit//2 + 1))


def check_span(a, result, limit):
    mask = (1 << (limit + 1)) - 1
    delta = odd_squares(1, limit)
    residual = result & mask
    for d in range(1, a, 2):
        odd = packed(block(a, d, limit))
        if residual >> d & 1:
            residual ^= odd
        if residual >> (d + 1) & 1:
            residual ^= multiply(odd, delta, mask)
    assert not residual & ((1 << (a + 1)) - 1)
    even = half(residual, limit)
    assert bool(residual) == (a >= 8)
    assert bool(even) == (a >= 16)
    print("Span", a, residual.bit_count(), even.bit_count())


def check_halvings():
    limit = 1 << 19
    mask = (1 << (limit + 1)) - 1
    delta = odd_squares(1, limit)
    for r in range(2, 6):
        a = 1 << r
        m = a//2
        coefficients = block(a, a - 1, limit)
        first = multiply(delta, packed(coefficients), mask)
        # Read every fourth target of U^m via the reversed R^2 inner product.
        prefactor = multiply(first, 1 ^ odd_squares(2*a, limit), mask)
        reversed_square = bytearray(limit + 1)
        reversed_square[::2] = coefficients[:limit//2 + 1][::-1]
        reverse = packed(reversed_square)
        selected = 0
        for index in range(0, limit + 1, 1 << (m + 2)):
            parity = (prefactor & (reverse >> (limit - index))).bit_count() & 1
            selected |= parity << (index >> (m + 2))
        expected = odd_squares(1, limit >> (m + 2))
        assert selected == (expected if r % 2 else 0)
        assert not half(selected, limit >> (m + 2))
        dyadic_squares = integer_squares = 0
        for s in range(1, m + 1):
            first = half(first, limit >> (s - 1))
            size = limit >> s
            odd_mask = 2*((1 << size) - 1)//3
            assert first & odd_mask
            if first & (2*((1 << size) - 1)//255):
                dyadic_squares += 1
            if first & odd_squares(1, size):
                integer_squares += 1
        assert first == odd_squares(1, limit >> m)
        assert not half(first, limit >> m)
        print("Halving levels", r, "marks", first.bit_count(), selected.bit_count())
        print("Dyadic and integer odd square classes", dyadic_squares, integer_squares)


def shifted(poly, delta, index=0):
    """Translate (Delta degree, squarefree L index) by a disjoint monomial."""
    return {(p + delta, j + index) for p, j in poly}


def check_cubes():
    # S_1 = Delta. At each step use R_i S_i = Delta^(2^i).
    linear = {(1, 0)}
    square = {(2, 0)}
    cube = {(3, 0)}
    for r in range(2, 10):
        m = 1 << (r - 1)
        h = m//2
        odd = shifted(linear, 2*m) ^ cube
        constant = {(3*m, 0)} ^ shifted(linear, 2*m) ^ shifted(square, m)
        current = constant ^ shifted(odd, 0, h)
        assert {p for p, j in current if j == m - 1} == {
            1 + (2 << i) for i in range(r)
        }
        assert all(p.bit_count() <= (2 if j >= m - 2 else 3) for p, j in current)
        exponents = current ^ shifted(current, 4*m)
        levels = [j + p.bit_count() for p, j in exponents]
        assert max(levels) == m + 2 and levels.count(m + 2) == r
        print("Cubic terms", r, len(current), levels.count(m + 2))
        cube = current ^ odd
        square = {(2*m, 0)} ^ square ^ shifted(square, 0, h) ^ shifted(linear, m)
        linear = {(m, 0)} ^ linear ^ shifted(linear, 0, h)


if __name__ == "__main__":
    check_first_step()
    check_halvings()
    check_cubes()
