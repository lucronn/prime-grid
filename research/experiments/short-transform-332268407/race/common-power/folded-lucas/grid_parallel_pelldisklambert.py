"""Check the binary Lambert family at length 64 by Sturm and odd power norms."""

from math import gcd, isqrt
from time import process_time

from flint import ctx, nmod_poly

LENGTH = 64
MODULUS = 4 * LENGTH
DEGREE = 32
WEIGHT = 12 * DEGREE + 1
STURM = WEIGHT * (3 * MODULUS) // 12
PRECISION = STURM + 1


def binary(coefficients):
    return nmod_poly(coefficients, 2)


def coordinates():
    """Build delta and lambda from independent lists of square exponents."""
    delta = binary([])
    for root in range(1, isqrt(STURM) + 1, 2):
        delta[root**2] = 1
    u = binary([])
    for scale in (1, 5):
        for root in range(1, isqrt(STURM // scale) + 1):
            u[scale * root**2] = 1
    zeta = (1 + u) * (1 + u + u**2) ** 5
    assert (u * zeta).truncate(PRECISION) == delta
    return delta


def lambert_family():
    """Pack X coefficients in each integer, then transpose to polynomials in z."""
    mask = (1 << LENGTH) - 1
    weights = {}
    residue = 1
    constant = 0
    unit = 1
    for _ in range(LENGTH):
        assert residue % 4 == 1 and residue not in weights
        weights[residue] = weights[MODULUS - residue] = unit
        quotient, residue = divmod(-3 * residue, MODULUS)
        unit = (unit ^ (unit << 1)) & mask
        if quotient % 2:
            constant ^= unit
    assert residue == unit == 1 and len(weights) == 2 * LENGTH and constant & 1
    packed = [constant] + [0] * STURM
    for divisor in range(1, PRECISION, 2):
        contribution = (weights[divisor % MODULUS] << 1) & mask
        for n in range(divisor, PRECISION, divisor):
            packed[n] ^= contribution
    family = [binary([(value >> j) & 1 for value in packed]) for j in range(LENGTH)]
    assert family[0] == 1
    return family


def certify(family, delta):
    """Solve B=R F in increasing X order and recover the polynomial in delta."""
    powers = [binary([1])]
    for _ in range(DEGREE):
        powers.append(powers[-1].mul_low(delta, PRECISION))

    # In characteristic two z d/dz retains precisely the odd exponents.
    z = binary([0, 1])
    rows = [binary([])]
    result = [binary([])]
    for j in range(1, LENGTH):
        row = z * family[j].derivative()
        for k in range(1, j):
            row += rows[k].mul_low(family[j - k], PRECISION)
        rows.append(row)
        polynomial = binary([])
        residual = row
        for exponent in range(1, min(j, DEGREE) + 1):
            if residual[exponent]:
                polynomial[exponent] = 1
                residual = residual + powers[exponent]
        assert residual.is_zero(), j
        result.append(polynomial)
    assert max(row.degree() for row in result) == DEGREE
    assert [terms(row) for row in result[1:9]] == [
        [1],
        [1, 2],
        [],
        [1, 2, 4],
        [1],
        [1, 3],
        [],
        [1, 2, 3, 4, 8],
    ]

    # The first two entries of A=(F-D)/X satisfy separate quadratic equations.
    w = family[1] + int(family[1][0])
    h = family[2] + int(family[2][0])
    square = w.mul_low(w, PRECISION)
    assert square + w == delta
    assert h.mul_low(h, PRECISION) + h == delta.mul_low(square, PRECISION)
    return result


def terms(polynomial):
    return [i for i, coefficient in enumerate(polynomial.coeffs()) if coefficient]


def factor_unit(series):
    """Write a unit as a product of (1 + coefficient * X^n) to its precision."""
    assert series[0] == 1
    product = [binary([1])] + [binary([]) for _ in series[1:]]
    factors = []
    for n in range(1, len(series)):
        coefficient = product[n] + series[n]
        if coefficient.is_zero():
            continue
        factors.append((n, coefficient))
        for j in range(len(series) - 1, n - 1, -1):
            product[j] += coefficient * product[j - n]
    assert product == series
    return factors


def odd_norm(factors, d):
    """Norm along X -> X^d using gcds, with coefficients in F_2[delta]."""
    size = (LENGTH + d - 1) // d
    result = [binary([1])] + [binary([]) for _ in range(size - 1)]
    for n, coefficient in factors:
        count = gcd(n, d)
        exponent = n // count
        if exponent >= size:
            continue
        scalar = coefficient ** (d // count)
        for _ in range(count):
            for j in range(size - 1, exponent - 1, -1):
                result[j] += scalar * result[j - exponent]
    return result


def artin_schreier(rhs):
    """Solve y^2+y=rhs in F_2[delta], selecting the zero constant."""
    value = binary([])
    residual = rhs
    while not residual.is_zero():
        degree = residual.degree()
        assert degree > 0 and degree % 2 == 0
        term = binary([])
        term[degree // 2] = 1
        value += term
        residual = residual + term + term**2
    assert value**2 + value == rhs
    return value


def norm_checks(rows):
    """Independently verify polynomiality of P_d(U)/U for every odd d below L."""
    unit = [binary([1]), *rows[1:]]
    factors = factor_unit(unit)
    degrees = []
    for d in range(3, LENGTH, 2):
        ratio = odd_norm(factors, d)
        solution = [binary([1])]
        for j in range(1, len(ratio)):
            rhs = binary([])
            for i in range(1, j + 1):
                ratio[j] += unit[i] * ratio[j - i]
            for i in range(1, j + 1):
                rhs += ratio[i] * solution[j - i]
            solution.append(artin_schreier(rhs))
        degrees.append(max(row.degree() for row in solution))
    assert len(degrees) == 31 and max(degrees) == 31
    print("Odd norms and maximum polynomial degree", len(degrees), max(degrees))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to run the certificate")
    start = process_time()
    ctx.threads = 1
    assert STURM == 24_640
    polynomials = certify(lambert_family(), coordinates())
    print("Length, modulus, verified through z degree", LENGTH, MODULUS, STURM)
    print("First eight exponent sets", [terms(row) for row in polynomials[1:9]])
    print("Maximum degree and last exponent set", DEGREE, terms(polynomials[-1]))
    norm_checks(polynomials)
    print("CPU seconds", round(process_time() - start, 3))
