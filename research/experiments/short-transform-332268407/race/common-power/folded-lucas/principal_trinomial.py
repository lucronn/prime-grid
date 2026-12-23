"""Exact gcd of a Proth candidate and three shifted terms via two short relations."""

from math import gcd
from random import Random
from statistics import median
from time import process_time

from flint import fmpz, fmpz_mat, fmpz_poly

X = fmpz_poly([0, 1])


def short_rows(m, k, e, f, coefficients):
    weight = (k*sum(map(abs, coefficients))).bit_length()
    basis = fmpz_mat([[weight, 0, e], [0, weight, f], [0, 0, m]])
    reduced, transform = basis.lll(transform=True, delta=0.99, eta=0.501)
    assert abs(transform.det()) == 1
    rows = []
    for i, relation in enumerate(transform.tolist()[:2]):
        a, b, c = map(int, relation)
        shift = a*e+b*f+c*m
        assert list(map(int, reduced.tolist()[i])) == [weight*a, weight*b, shift]
        rows.append((a, b, c, shift))
    return rows


def polynomial(k, coefficients, row):
    """Eliminate Y from a Laurent relation using A + BX + CY = 0."""
    a, b, c, shift = row
    A, B, C = coefficients
    numerator = -A-B*X
    left = (X**max(a, 0) * numerator**max(b, 0) * C**max(-b, 0)
            * ((fmpz(k)**max(-c, 0)) << max(-shift, 0)))
    right = (X**max(-a, 0) * numerator**max(-b, 0) * C**max(b, 0)
             * ((fmpz(k)**max(c, 0)) << max(shift, 0)))
    return (-left if c % 2 else left)-right


def direct(m, k, e, f, coefficients):
    A, B, C = coefficients
    n = 1+(fmpz(k) << m)
    value = A+(fmpz(B) << e)+(fmpz(C) << f)
    return n.gcd(value)


def eliminate(m, k, e, f, coefficients):
    assert m > 0 and k > 0 and e >= 0 and f >= 0 and all(coefficients)
    rows = short_rows(m, k, e, f, coefficients)
    p, q = (polynomial(k, coefficients, row) for row in rows)
    bound = (p.height_bits()+p.length().bit_length())*q.degree()
    bound += (q.height_bits()+q.length().bit_length())*p.degree()
    if not p or not q or max(p.degree(), q.degree()) == 0:
        return fmpz(0), bound
    return abs(p.resultant(q)), bound


def project(m, k, e, f, coefficients, cover):
    # Every divisor we want divides the resultant. Conjugate roots can add others.
    candidate = cover.gcd(1+k*pow(fmpz(2), m, cover))
    if candidate == 1:
        return candidate, candidate
    A, B, C = coefficients
    value = A+B*pow(fmpz(2), e, candidate)+C*pow(fmpz(2), f, candidate)
    return candidate.gcd(value), candidate


def compressed(m, k, e, f, coefficients):
    cover, bound = eliminate(m, k, e, f, coefficients)
    if not cover:
        return direct(m, k, e, f, coefficients), 0, 0
    assert cover.bit_length() <= bound+1
    answer, candidate = project(m, k, e, f, coefficients, cover)
    return answer, cover.bit_length(), candidate


def controls():
    assert compressed(37, 5, 36, 37, (1, 2, 4)) == (1+(5 << 37), 0, 0)
    assert compressed(4, 4, 1, 2, (1, 2, 2))[0] == 13
    rng = Random(199171)
    cases = nonunit = repeated = excess = fallback = 0
    for m in (5, 9, 17, 31, 67, 137, 503, 8179):
        for k in range(2, 152, 3):
            for _ in range(6):
                e, f = sorted(rng.sample(range(1, m), 2))
                coeffs = tuple(rng.choice((-25, -7, -5, -1, 1, 3, 5, 7)) for _ in range(3))
                answer, bits, candidate = compressed(m, k, e, f, coeffs)
                expected = gcd(1+(k << m), coeffs[0]+(coeffs[1] << e)+(coeffs[2] << f))
                assert answer == expected
                cases += 1
                nonunit += expected > 1
                repeated += any(expected % (p*p) == 0 for p in (5, 7, 11, 13, 17))
                excess += candidate > expected
                fallback += not bits
    assert nonunit and repeated and excess
    print("Trinomials, nonunit, repeated, excess, fallback", cases, nonunit,
          repeated, excess, fallback)


def compare():
    for m in (100003, 1000003, 4000009):
        args = m, 29, m*310123//1000000, m*797342//1000000, (1, -1, 1)
        shorter, longer = [], []
        for _ in range(3):
            start = process_time()
            answer, bits, _ = compressed(*args)
            middle = process_time()
            actual = direct(*args)
            end = process_time()
            assert answer == actual and bits
            shorter.append(middle-start)
            longer.append(end-middle)
        print("Trinomial m, cover bits, compressed and direct ms", m, bits,
              round(1000*median(shorter), 4), round(1000*median(longer), 4))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the arithmetic checks")
    controls()
    compare()
