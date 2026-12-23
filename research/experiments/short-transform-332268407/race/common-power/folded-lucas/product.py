"""Lucas products on an arithmetic progression over arbitrary odd moduli."""

from math import comb, gcd, prod

from flint import fmpz, fmpz_mod_poly_ctx, fmpz_poly


def trace(x, n, modulus):
    """Return U^n + U^(-n) from x = U + U^(-1), using a Lucas ladder."""
    left, right = 2, x
    for digit in bin(n)[2:]:
        middle = (left * right - x) % modulus
        if digit == "0":
            left, right = (left * left - 2) % modulus, middle
        else:
            left, right = middle, (right * right - 2) % modulus
    return left


def progression(x, initial, step, count, modulus):
    """Traces at initial, initial+step, ... with one product per update."""
    current = trace(x, initial, modulus)
    previous = trace(x, abs(initial - step), modulus)
    stride = trace(x, step, modulus)
    values = []
    for _ in range(count):
        values.append(current)
        previous, current = current, (stride * current - previous) % modulus
    return values


def paired_product(x, first, width, rows, modulus):
    """Product of traces at first+6*j for 0 <= j < 2*width*rows."""
    if min(first, width, rows) <= 0 or modulus < 2:
        raise ValueError("invalid rectangle")
    offsets = progression(x, 6, 12, width, modulus)
    first_center = first + 3 * (2 * width - 1)
    centers = progression(x, 2 * first_center, 24 * width, rows, modulus)
    ring = fmpz_mod_poly_ctx(modulus)
    layer = [ring([c, 1]) for c in offsets]
    while len(layer) > 1:
        pairs = [layer[i] * layer[i+1] for i in range(0, len(layer)-1, 2)]
        if len(layer) % 2:
            pairs.append(layer[-1])
        layer = pairs

    values = layer[0].multipoint_evaluate(centers)
    result = 1
    for value in values:
        result = result * int(value) % modulus
    return result


def prime_product(m, first, width, rows, indices):
    """Calculate the prime product on a subset of the multiplier rectangle."""
    length = 2 * width * rows
    if m < 4 or m % 2 or first % 6 != 5 or first <= 0:
        raise ValueError("require even m >= 4 and positive first = 5 mod 6")
    if first + 6 * (length - 1) >= (1 << m) - 1:
        raise ValueError("block too wide for factor exclusion")
    indices = list(indices)
    if len(set(indices)) != len(indices) or any(i < 0 or i >= length for i in indices):
        raise ValueError("indices must be distinct positions inside the rectangle")
    if not indices:
        return 1
    modulus = prod(fmpz(((first + 6 * j) << m) - 1) for j in indices)
    x = fmpz(4)
    for _ in range(m - 2):
        x = (x * x - 2) % modulus
    tail = paired_product(x, first, width, rows, modulus)
    return gcd(modulus, tail)


def recover(residue, m, first, length, bits=667, cap=4):
    """Decode a product modulo 2^bits-1 when the number of primes is <= cap."""
    base = 1 << (m % bits)
    bound = first + 6 * (length - 1)
    largest = max(comb(cap, i) * bound ** i for i in range(cap + 1))
    if largest >= base or (bound * base) ** cap >= 1 << bits:
        raise ValueError("insufficient coefficient or product width")
    if not 0 < residue < (1 << bits) - 1:
        return None
    size = 0
    while base ** (size + 1) <= residue:
        size += 1
    if size > cap:
        return None
    # Read the alternating elementary symmetric coefficients from low to high.
    current = residue
    coefficients = []
    for i in range(size + 1):
        sign = (-1) ** (size - i)
        coefficient = sign * ((sign * current) % base)
        coefficients.append(coefficient)
        current = (current - coefficient) // base
    if current or coefficients[0] != (-1) ** size:
        return None
    polynomial = fmpz_poly([(-1) ** size * c for c in reversed(coefficients)])
    roots = [int(k) for k, mult in polynomial.roots() if mult == 1]
    if len(roots) != size:
        return None
    if any(k < first or k > bound or (k - first) % 6 for k in roots):
        return None
    if prod(k * base - 1 for k in roots) != residue:
        return None
    return sorted((k - first) // 6 for k in roots)
