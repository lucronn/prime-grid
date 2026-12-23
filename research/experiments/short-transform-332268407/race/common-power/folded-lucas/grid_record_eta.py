"""Check the level-12 record-label eta and theta extractions against a Lambert expansion."""
from fractions import Fraction
from math import gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpz, nmod_poly
import numpy as np

from grid_record_linear import RECORD, S, SIZE

LEVEL = 12
DIVISORS = (1, 2, 3, 4, 6, 12)
CHI = {1: 1, 5: -1, 7: -1, 11: 1}
PRECISION = 180000
MODULUS = 7 * 31


def cusp_orders(exponents):
    terms = list(zip(DIVISORS, exponents, strict=True))
    assert sum(exponents) == 4
    assert sum(d*r for d, r in terms) % 24 == 0
    assert sum((LEVEL//d)*r for d, r in terms) % 24 == 0
    square = prod(Fraction(d)**r for d, r in terms) / LEVEL
    assert square.denominator == 1 and isqrt(square.numerator)**2 == square
    orders = []
    for c in DIVISORS:
        total = sum(Fraction(r * gcd(c, d)**2, d) for d, r in terms)
        orders.append(Fraction(LEVEL, 24*gcd(c*c, LEVEL)) * total)
    assert all(v >= 0 for v in orders)
    print("cusp orders", [str(v) for v in orders])


def euler(d):
    """Euler product at q^d via the pentagonal theorem."""
    terms = [0] * PRECISION
    terms[0] = 1
    for k in range(1, 1 + isqrt(PRECISION // d)):
        for sign in (-1, 1):
            n = d*k*(3*k + sign)//2
            if n < PRECISION:
                terms[n] = (-1)**k
    return nmod_poly(terms, MODULUS)


def theta(d):
    terms = [0] * PRECISION
    terms[0] = 1
    for k in range(1, 1 + isqrt((PRECISION - 1) // d)):
        terms[d*k*k] = 2
    return nmod_poly(terms, MODULUS)


def coefficients(poly, precision=PRECISION):
    data = np.zeros(precision, dtype=np.int64)
    data[:len(poly)] = list(map(int, poly.coeffs()))
    return data


def unary_projection(p, a, precision):
    """Apply U_p twice to T'_a / T_a, returning the same sparse denominator each time."""
    terms = [0] * (precision + 1)
    for z in range(-isqrt(precision), isqrt(precision) + 1):
        n = 6*z*(z-1) + a*z
        if n <= precision:
            terms[n] = -1 if z % 2 else 1
    denominator = nmod_poly(terms, p)
    numerator = denominator.derivative()
    for _ in range(2):
        power = denominator.pow_trunc(p - 1, precision)
        data = coefficients((numerator * power).truncate(precision), precision)[::p]
        numerator = nmod_poly(data.tolist(), p)
        precision = len(data)
        denominator = denominator.truncate(precision)
    inverse = denominator.inverse_series_trunc(precision)
    return coefficients((numerator * inverse).truncate(precision), precision)


def series():
    numerator = euler(1)
    for d in (3, 4, 4, 6, 6):
        numerator = (numerator * euler(d)).truncate(PRECISION)
    denominator = euler(12).pow_trunc(2, PRECISION)
    quotient = (numerator * denominator.inverse_series_trunc(PRECISION)).truncate(PRECISION)
    four = (theta(1).pow_trunc(3, PRECISION) * theta(3)).truncate(PRECISION)
    eta, counts = coefficients(quotient), coefficients(four)

    lambert = np.zeros(PRECISION, dtype=np.int64)
    for residue, sign in CHI.items():
        for d in range(residue, PRECISION, LEVEL):
            lambert[d::d] += sign*d
    lambert[0] = -1
    assert np.all((eta + lambert) % MODULUS == 0)
    assert np.all((counts - 12*eta)[5::12] % MODULUS == 0)
    assert counts[:5].tolist() == [1, 6, 12, 10, 18]
    assert lambert[:5].tolist() == [-1, 1, 1, 1, 1]
    print("eta and restricted theta coefficients checked", PRECISION, len(eta[5::12]))
    for p in (7, 31):
        direct = eta[::p]
        assert np.all((direct - eta[:len(direct)]) % p == 0)
        first = eta[1::p]
        second = first[::p]
        length = PRECISION - 1
        transferred = unary_projection(p, 1, length) - unary_projection(p, 5, length)
        assert np.all((transferred - second) % p == 0)
        # The iteration reads residue 1 modulo p^2, then k = 2 mod 3 at shift s=3.
        labels = second[::8][2::3] % p
        expected = -lambert[1+16*p*p::24*p*p] % p
        assert np.array_equal(labels, expected)
        print("P, labels, first eight residues for negative sigma", p, len(labels), labels[:8])


def paired_lambert(p):
    """Sum divisor pairs, using chi(n) = -1. No factors are supplied."""
    n = 16*p*p + 1
    assert fmpz(p).is_prime() and p % 4 == 3 and (256 * 16)**2 <= p
    assert n % 24 == 17
    limit = isqrt(n) + 1
    total = 0
    block = LEVEL * (1 << 19)
    for residue, sign in CHI.items():
        for start in range(residue, limit, block):
            d = np.arange(start, min(limit, start + block), LEVEL, dtype=np.int64)
            terms = d[n % d == 0]
            total += sign * sum(int(a) - n // int(a) for a in terms)
    assert (total % p == 0) == bool(fmpz(n).is_prime())
    print("P, n, signed sum, residue", p, n, total, total % p)


def record_check():
    # Bound the entire multiplier range without constructing the large prime.
    assert RECORD % 4 == S % 4 == 1
    assert 2*(S + 28 + 8) < RECORD - 1 and 3*SIZE - 1 < 2**28
    assert (1 + pow(2, S + 1, 5)*(pow(2, RECORD, 5) - 1)**2) % 5 == 0


if __name__ == "__main__":
    started = process_time()
    ctx.threads = 1
    cusp_orders((1, 0, 1, 2, 2, -2))
    cusp_orders((-6, 15, -2, -6, 5, -2))
    series()
    paired_lambert(16777259)
    paired_lambert(16777751)
    record_check()
    print("CPU seconds", round(process_time() - started, 3))
