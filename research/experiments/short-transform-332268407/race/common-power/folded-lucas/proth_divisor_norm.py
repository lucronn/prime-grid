"""Quadratic sign of selected ideals and checks of the sparse norm bounds."""

from collections import Counter
from itertools import product
from math import gcd

from flint import ctx, fmpz, fmpz_mat

PRIZE_M = 332_192_816
TAG = 134_217_773


def check_selected_ideals():
    u = (1 + pow(2, PRIZE_M, TAG)) % TAG
    assert fmpz(TAG).is_prime() and pow(u, (TAG - 1) // 2, TAG) == TAG - 1

    # At these exponents the test candidates are 3 modulo 7, a nonsquare.
    cases = hits = 0
    for m in (4, 10, 16):
        b = 1 << m
        norm_product = 1
        count = 0
        for h in range(1, b, 42):
            n = 1 + b * h
            assert n % 7 == 3 and n % 24 == 17
            r = pow(3, h, n)
            ideal_norm = gcd(n, pow(r, b // 2, n) + 1)
            prime = bool(fmpz(n).is_prime())
            assert ideal_norm == (n if prime else 1)
            norm_product = norm_product * ideal_norm % 7
            count += prime
            cases += 1
            assert pow(norm_product, 3, 7) == (-1)**count % 7
        hits += count
    assert 0 < hits < cases
    print("Selected ideals, hits, prize tag", cases, hits, u)


def square(values):
    result = [0] * (2 * len(values) - 1)
    for i, left in enumerate(values):
        if left:
            for j, right in enumerate(values):
                result[i + j] += left * right
    return result


def norm(d, terms, determinant=False):
    """Norm in Z[x]/(x^(d/2)+1) by pairing x and -x at every level."""
    n = d // 2
    row = [0] * n
    for exponent, coefficient in terms:
        power, index = divmod(exponent, n)
        row[index] += coefficient * (-1)**power
    if determinant:
        # Independently take the determinant of multiplication on the
        # integral power basis. Column j represents x^j times the input.
        matrix = [[row[i - j] if i >= j else -row[i - j]
                   for j in range(n)] for i in range(n)]
        expected = abs(int(fmpz_mat(matrix).det()))
    while len(row) > 1:
        even = square(row[::2]) + [0]
        odd = [0] + square(row[1::2])
        paired = [x - y for x, y in zip(even, odd)]
        half = len(row) // 2
        row = [paired[i] - paired[i + half] for i in range(half)]
    result = abs(row[0])
    if determinant:
        assert result == expected
    return result


def valuation(n):
    assert n
    return (n & -n).bit_length() - 1


def odd_part(n):
    return n >> valuation(n)


def normalized_case(d, a, u, c, e):
    value = norm(d, [(0, a), (1, u), (e, c)], determinant=d <= 32)
    k = gcd(d, e)
    dyadic = 0 if (a + u + c) % 2 else (1 if u % 2 else k)
    assert valuation(value) == dyadic
    odd = value >> dyadic
    if e == 2 and a == c:
        # Also compute the reciprocal polynomial norm by its root traces.
        trace, scale = -u, a
        exponent = 1
        while exponent < d // 2:
            trace, scale = trace**2 - 2 * scale**2, scale**2
            exponent *= 2
        assert value == abs(2 * scale + trace)
        if u == 2 * a:
            assert value == 4 and odd == 1
            return "ramified square"
        if u > 2 * a:
            assert value >= 3**(d // 4)
            return "outside unit circle"
        if a == 1:
            assert value == 1
            return "unit"
        return "quadratic logarithm"

    tau = norm(d, [(d - 1, a), (1, -a), (e - 1, c), (d + 1 - e, -c)])
    assert tau > 0 and value**2 >= u**(d // 2) * tau
    if u >= 2:
        if k == d // 4 and dyadic == k:
            assert value >= 2**(2 * k - 2) and odd >= 2**(k - 2)
            return "order four"
        assert odd >= 2**(d // 8)
        return "imaginary part"
    if a != c:
        assert value >= (a * c)**(d // 4)
        return "unequal outer coefficients"
    if a >= 2:
        assert value >= a**(d // 4)
        return "common coefficient"
    assert value**48 >= 2**d
    return "three units"


def check_norms():
    branches = Counter()
    for d in (8, 16, 32, 64):
        for a, u, c in product(range(1, 5), repeat=3):
            if gcd(a, u, c) != 1:
                continue
            for e in range(2, d, 2):
                if e != d // 2:
                    branches[normalized_case(d, a, u, c, e)] += 1
    assert len(branches) == 9
    print("Normalized triples and branches", sum(branches.values()), dict(branches))

    # Signed and shifted terms, with common factors, collisions and zeros.
    # Lifting from d to 2d doubles the field degree.
    count = zeros = 0
    for j, k in product(range(16), repeat=2):
        for a, u, c in [(1, -1, 1), (2, -4, 2), (3, 6, -9)]:
            terms = [(3, a), (j, u), (k, c)]
            value = norm(16, terms, determinant=True)
            lifted = norm(32, [(2 * i, v) for i, v in terms], determinant=True)
            assert lifted == value**2
            if not value:
                zeros += 1
            else:
                assert odd_part(lifted) == odd_part(value)**2
            count += 1
    assert 0 < zeros < count
    print("Signed lift checks, zeros", count, zeros)

    for d in (8, 16, 32, 64):
        for a, c in product(range(1, 5), repeat=2):
            value = norm(d, [(0, a), (1, c)], determinant=True)
            assert value == a**(d // 2) + c**(d // 2)


def check_constants():
    assert (16 * 2 * 2)**(2 * (2 + 2)) == 2**48
    # For d=2^s, log d < s. The ratio s/2^s decreases for s >= 2.
    assert 2**50 * 64 <= 2**64 // 256
    assert (17**3) > 4 * (9**3)
    # The odd part of a nonunit norm exceeds the size of every possible
    # product of candidates. Only the exponents of the bounds are compared.
    assert (PRIZE_M + 3225) * 2**26 < 2**55
    assert PRIZE_M - 64 > 55
    print("Bound exponents", PRIZE_M - 64, (PRIZE_M + 3225) * 2**26)


if __name__ == "__main__":
    ctx.threads = 1
    check_selected_ideals()
    check_norms()
    check_constants()
