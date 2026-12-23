"""Exact checks for signed carries in Z[X]/(X^d+1). See folded.md."""

from itertools import combinations, product
from math import gcd

from roots import quartic_norm


def quartic_squares():
    squares = set()
    for a, b, c, d in product(range(16), repeat=4):
        squares.add(((a*a - 2*b*d - c*c) % 16, (2*a*b - 2*c*d) % 16,
                     (2*a*c + b*b - d*d) % 16, (2*a*d + 2*b*c) % 16))
    return squares


def in_span(vector, columns):
    """Binary elimination, one bit per ring coefficient."""
    basis = {}
    for column in columns:
        while column:
            pivot = column.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = column
                break
            column ^= basis[pivot]
    while vector:
        pivot = vector.bit_length() - 1
        if pivot not in basis:
            return False
        vector ^= basis[pivot]
    return True


def square_mod_four(target):
    """Decide solvability using all lifts of the characteristic-two root."""
    degree = len(target)
    half = degree // 2
    assert not any(target[1::2])
    # The initial root U has only low powers. All other binary roots are
    # U + (1+X^half)W. A lift by a multiple of 2 has the same square mod 4.
    support = [i for i in range(half) if target[2*i] % 2]
    difference = list(target)
    for i in support:
        for j in support:
            difference[i+j] -= 1
    assert all(k % 2 == 0 for k in difference)
    right = sum(1 << i for i, k in enumerate(difference) if k % 4)
    columns = []
    for j in range(half):
        # (square - U²)/2 modulo 2 at W=X^j.
        column = 1 << ((half + 2*j) % degree)
        for i in support:
            column ^= 1 << (i+j)
            column ^= 1 << ((half+i+j) % degree)
        columns.append(column)
    return in_span(right, columns)


def check_two_terms(degree, quartic):
    """Enumerate T=XS rather than S. Multiplication by X permutes signs."""
    total = passed = 0
    for i, j in combinations(range(0, degree, 2), 2):
        for a, b in product((-1, 1), repeat=2):
            target = [1] + [0] * (degree - 1)
            target[i] -= a
            target[j] -= b
            expected = i == 0 and a == 1
            observed = square_mod_four(target)
            if degree == 4:
                direct = tuple(v % 16 for v in target) in quartic
                assert direct == expected
            assert observed == expected, (degree, i, j, a, b)
            total += 1
            passed += int(observed)
    print(f"d={degree}: {passed} of {total} pass locally")


def check_minors(degree, s, height):
    """Sufficient condition uniform in x<2^(2s), for odd support."""
    norm_squared = (degree // 2) * height**2
    a = (height + 1).bit_length() - 1
    power = 2*s - a - 2
    assert power >= 1
    assert 16 * (1 << (2*s)) * norm_squared**2 <= 1 << (2*power)
    return power


def positive_control():
    x = 470832
    h = (408, 0, 408, -577)
    square = [0] * 4
    for i, a in enumerate(h):
        for j, b in enumerate(h):
            sign = 1 if i + j < 4 else -1
            square[(i+j) % 4] += sign * a * b
    # S = X - X^3, (x-X)S + 1 = x X - X^2 - x X^3.
    assert square == [0, x, -1, -x]
    assert quartic_norm(square) == quartic_norm(h)**2
    value = sum(a*x**i for i, a in enumerate(h))
    n = x**4 + 1
    factors = gcd(value - 1, n), gcd(value + 1, n)
    assert min(factors) > 1 and factors[0]*factors[1] == n
    print(f"Outside x<2^(2s): x={x}, factors={factors}")


if __name__ == "__main__":
    quartic = quartic_squares()
    for d in (4, 16, 32, 64):
        check_two_terms(d, quartic)
    for d, s in ((1 << 22, 40), (1 << 11, 81120)):
        for height in (1, 32):
            power = check_minors(d, s, height)
            print(f"d={d}, s={s}, height={height}: minors vanish with Q=2^{power}")
    positive_control()
