"""Exact third-phase continued-fraction determinant products on a geometric grid."""
from math import gcd

from flint import fmpz_mod_poly_ctx, nmod_poly


def norm(a, b):
    """Norm of a+bX for X²=X-1. Arguments may also be polynomials."""
    return a * a + a * b + b * b


def norm_leaf(poly, r, z):
    """Product of five integer norm polynomials, independently of X."""
    a, b = poly([2, -2 * z]), poly([-2, 4 * z])
    c, d = poly([2, -2]), poly([-2, 4])

    def shifted(k, left, right):
        # (X+k)(left+right X)-2
        return norm(k * left - right - 2, left + (k + 1) * right)

    positive = norm(r * a - 1, r * b) * shifted(2 * r, a, b)
    negative = norm(-r * c - 1, -r * d) * shifted(-2 * r, c, d)
    pair_a = r * (a * c - b * d) + a - c
    pair_b = r * (a * d + b * c + b * d) + b - d
    return positive * negative * norm(pair_a, pair_b)


def oriented_leaf(poly, r, z, x, modulus):
    """Five determinants in their original orientation, including all poles."""
    lam = (2 * x - 1) % modulus
    high = poly([1 - lam, 2 * lam * z % modulus])
    low = poly([1 - lam, 2 * lam])
    positive = (r * high - 1) * ((x + 2 * r) * high - 2)
    negative = (-r * low - 1) * ((x - 2 * r) * low - 2)
    pair = r * high * low + high - low
    return positive * negative * pair


def boundary(length, modulus, x):
    """Diagonal B_j against A_j,C_j and the extra column A_L."""
    value = power = 1
    for j in range(length):
        k = 2 * (j - length)
        if x is None:
            a = 2 - 2 * power
            b = 4 * power - 2
            tail = norm(k * a - b - 2, a + (k + 1) * b)
            diagonal = 12 * power * power
        else:
            d = (1 + (2 * power - 1) * (2 * x - 1)) % modulus
            tail = (x + k) * d - 2
            diagonal = 2 - x * d
        value = value * diagonal * tail % modulus
        power = 3 * power % modulus
    return value


def triangular_product(length, modulus, x=None):
    """Return the oriented product for a root x, or its shared norm if omitted."""
    if length < 1 or modulus < 2 or gcd(3, modulus) != 1:
        raise ValueError("positive length and modulus greater than one coprime to 3 required")
    if x is not None:
        x %= modulus
        if (x * x - x + 1) % modulus:
            raise ValueError("x must solve X²-X+1 modulo the modulus")
    if modulus.bit_length() <= 63:
        def poly(coefficients):
            return nmod_poly(coefficients, modulus)
    else:
        poly = fmpz_mod_poly_ctx(modulus)

    edge = boundary(length, modulus, x)
    if length == 1:
        return edge
    powers = [1]
    for _ in range(length - 1):
        powers.append(3 * powers[-1] % modulus)

    # Both chirps are shared across all intervals in the tree.
    forward = [1]
    inverse = [1]
    q, qinv = 1, 1
    inverse_three = pow(3, -1, modulus)
    degree = 12 if x is None else 6
    for _ in range((degree + 1) * length):
        forward.append(forward[-1] * q % modulus)
        inverse.append(inverse[-1] * qinv % modulus)
        q = q * 3 % modulus
        qinv = qinv * inverse_three % modulus

    def rectangle(f, start, count):
        """Evaluate a row product at 3^start,...,3^(start+count-1)."""
        if count == 1:
            return int(f(powers[start]))
        d = f.degree()
        if d < 0:
            return 0
        first = [int(c) * inverse[i] % modulus for i, c in enumerate(f.coeffs())]
        second = forward[start:start + d + count]
        convolution = poly(first[::-1]) * poly(second)
        result = 1
        for j in range(count):
            result = result * int(convolution[d + j]) * inverse[start + j] % modulus
        return result

    def visit(a, b):
        """Rows l=a,...,b with columns j=a-1,...,l-1 and gap r=L-l."""
        if a == b:
            r = length - a
            if x is None:
                leaf = norm_leaf(poly, r, powers[r])
            else:
                leaf = oriented_leaf(poly, r, powers[r], x, modulus)
            return leaf, int(leaf(powers[a - 1]))
        mid = (a + b) // 2
        left, left_value = visit(a, mid)
        right, right_value = visit(mid + 1, b)
        shared = rectangle(right, a - 1, mid - a + 1)
        return left * right, left_value * right_value * shared % modulus

    _, value = visit(1, length - 1)
    return value * edge % modulus
