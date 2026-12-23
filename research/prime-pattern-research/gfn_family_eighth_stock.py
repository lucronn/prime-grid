"""Exact stock checks for the next dyadic progression. No candidate data."""

from fractions import Fraction
from math import isqrt


# The published z interval in gfn_family_arc.md encloses the positive
# radix interval strictly between 4*(L-1)**4 and 4*(U+1)**4.
L = 589_405_034_240
U = 640_080_325_293
LOW = 4 * (L - 1) ** 4 + 1
HIGH = 4 * (U + 1) ** 4 - 1
QUOTA = 1_550_678


def integer_root(value, degree):
    """Floor of the positive degree-th root, checked on both sides."""
    left = 0
    right = 1 << ((value.bit_length() + degree - 1) // degree)
    while right - left > 1:
        middle = (left + right) // 2
        if middle**degree <= value:
            left = middle
        else:
            right = middle
    assert left**degree <= value < (left + 1) ** degree
    return left


def eighth_root(value):
    root = isqrt(isqrt(isqrt(value)))
    assert root == integer_root(value, 8)
    return root


def monomial_count(coefficient, stride):
    # Write u = stride*j, j positive. The untwisted family needs u even.
    multiplier = coefficient * stride**8
    first = 1 + eighth_root((LOW - 1) // multiplier)
    last = eighth_root(HIGH // multiplier)
    assert multiplier * (first - 1) ** 8 < LOW <= multiplier * first**8
    assert multiplier * last**8 <= HIGH < multiplier * (last + 1) ** 8
    assert 4 * L**4 <= multiplier * first**8 <= multiplier * last**8 <= 4 * U**4
    count = last - first + 1
    print(f"A={coefficient}, u={stride*first}..{stride*last} by {stride}: {count}")
    return count


def chebyshev_constant():
    # z = 2*cos(j*pi/8). The nine nodes have squared values
    # 0, 2, 4, 2+sqrt(2), 2-sqrt(2). Their monic nodal polynomial
    # is z*(z^2-2)*(z^2-4)*(z^4-4*z^2+2).
    # The first normalized gap is (2-sqrt(2+sqrt(2)))/4 > 1/27.
    assert (50**2 - 2 * 27**2) ** 2 > 2 * 27**4
    coefficients = [1, -10, 34, -44, 16]
    derivative = [(9 - 2 * i) * c for i, c in enumerate(coefficients)]
    for square, expected in [(0, 16), (2, 16), (4, 32)]:
        assert sum(c * square ** (4 - i) for i, c in enumerate(derivative)) == expected

    # Horner reduction in Z[u]/(u^2-4u+2) checks both irrational squares.
    constant = linear = 0
    for coefficient in derivative:
        constant, linear = coefficient - 2 * linear, constant + 4 * linear
    assert (constant, linear) == (-16, 0)
    # The affine map z -> (2-z)/4 divides each 8-gap product by 4^8.
    total = 4**8 * (2 * Fraction(1, 32) + 7 * Fraction(1, 16))
    assert total == 2**15
    return int(total)


def argument_cap(leading, stride, weights):
    numerator = (HIGH - LOW) * weights
    denominator = 2 * leading * stride**8
    radius = eighth_root(numerator // denominator)
    assert denominator * radius**8 <= numerator < denominator * (radius + 1) ** 8
    return 28 + radius


def check_small_odd_primes():
    count = 0
    for p in range(3, 256, 2):
        if any(p % d == 0 for d in range(3, isqrt(p) + 1, 2)):
            continue
        square = p * p
        w = ((square - 1) & -(square - 1)).bit_length() - 1
        assert 3 <= w < 22
        assert pow(square, 1 << (25 - w), 1 << 25) == 1
        assert pow(square, 1 << (24 - w), 1 << 25) != 1
        assert p**8 >= 256
        count += 1
    print(f"Odd prime checks below 256: {count}")


def degree_caps(height, first, limit):
    caps = []
    for degree in range(first, 1025):
        gap = integer_root(height << degree, degree)
        cap = degree * (gap + 1)
        assert cap < limit
        caps.append(cap)
    print(f"Degrees {first}..1024: maximum {max(caps)} at {first + caps.index(max(caps))}")


def main():
    counts = [monomial_count(1, 2), monomial_count(16, 1)]
    assert sum(counts) < 48_000
    print(f"Disjoint union: {sum(counts)}")
    weights = chebyshev_constant()
    odd_leading = argument_cap(1, 2, weights)
    reflected = (argument_cap(1, 1, weights) + 1) // 2
    large_leading = argument_cap(128, 1, weights)
    assert argument_cap(256, 1, weights) == odd_leading
    print(f"Parity cap {odd_leading}, reflection cap {reflected}, |A|>=128 cap {large_leading}")
    assert max(odd_leading, reflected) < 1_390_000
    assert large_leading < QUOTA
    check_small_odd_primes()
    degree_caps(HIGH, 16, 32_000)
    degree_caps(U, 4, 7_200)


if __name__ == "__main__":
    main()
