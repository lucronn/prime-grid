"""Exact cyclotomic checks for the quadratic sum on xy = 0 modulo n."""

from collections import Counter
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz, fmpz_poly

from proth_cm58wraprange import HIGH, M


def gauss(n, coefficient, period=None):
    counts = [0] * n
    for x in range(n if period is None else period):
        counts[coefficient * x * x % n] += 1
    return fmpz_poly(counts)


def direct(n):
    counts = [0] * n
    for x in range(n):
        for y in range(n):
            if x * y % n == 0:
                counts[(x * x + y * y) % n] += 1
    return fmpz_poly(counts)


def check(n):
    cyclo = fmpz_poly.cyclotomic(n)
    numerator = direct(n) % cyclo
    factors = [(int(p), k) for p, k in fmpz(n).factor()]
    expected = fmpz_poly([1])
    moment = 1
    unit_average = 1
    for p, k in factors:
        q = p**k
        twist = pow(n // q, -1, p)
        expected *= p**(2 * (k // 2))
        unit_average *= p**(k // 2)
        if k % 2:
            local = gauss(n, twist * (n // p), period=p)
            expected = expected * (2 * local - 1) % cyclo
            unit_average *= 2
        moment *= q + 2 * k * (p - 1) * (q // p)
    assert numerator == expected % cyclo

    roots = witnesses = direct_moment = 0
    pencil = fmpz_poly([])
    inverse_four = pow(4, -1, n)
    for t in range(n):
        coefficient = (1 - t * t * inverse_four) % n
        term = gauss(n, coefficient)
        g = gcd(coefficient, n)
        assert term * gauss(n, -coefficient) % cyclo == n * g
        pencil += term
        direct_moment += g
        if g == n:
            roots += 1
            assert term == n
        if g > 1 and t not in (2, n - 2):
            assert any(1 < gcd(t + offset, n) < n for offset in (-2, 2))
            witnesses += 1
    assert roots == 2**len(factors)
    assert (gauss(n, 1) * pencil - n * numerator) % cyclo == 0
    assert direct_moment == moment
    prime = bool(fmpz(n).is_prime())
    assert (moment == 3 * n - 2) == (witnesses == 0) == prime

    # Sum the normalized pencil over every unit twist by permuting exponents.
    totals = [0] * n
    coefficients = pencil.coeffs()
    for a in range(1, n):
        if gcd(a, n) == 1:
            for j, count in enumerate(coefficients):
                totals[a * j % n] += int(count)
    assert fmpz_poly(totals) % cyclo == n * fmpz(n).euler_phi() * unit_average
    return prime, roots - 2, witnesses


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    counts = Counter()
    for modulus in [*range(3, 128, 2), 135, 169, 225, 315, 385]:
        is_prime, extra, hits = check(modulus)
        counts["prime" if is_prime else "composite"] += 1
        counts["extra roots"] += extra
        counts["factor witnesses"] += hits
    assert HIGH > 2**29 and M == 332_192_807
    max_factors = (M + 63) // 29
    assert (2 * isqrt(HIGH) - 1)**2 * 1000 > 3999 * isqrt(HIGH)**2
    print("Exact cyclotomic controls", counts)
    print("Distinct prime cap, extra-root probability exponent", max_factors, max_factors - M)
    print("CPU seconds", round(process_time() - start, 4))
