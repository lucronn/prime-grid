"""Check the two-block obstruction to constructing reverse Lucas roots."""
from math import factorial, gcd
from random import Random
from time import process_time

from flint import ctx, fmpz_mat, fmpz_poly
from gmpy2 import invert, mpq, mpz


MINIMUM = 332_192_807
CHECKPOINT = 332_268_407


def entry_limit(m, delta, amplitude):
    return 2 * m**2 * amplitude**2 * (3 + 2**((delta+1)//2)) * 2**(3*delta)


def max_bits(length, m, delta):
    # At amplitude 2^w the resultant bound is exactly constant * 2^(56w).
    # The constant is even, so it cannot give equality at 2^length - 1.
    height = factorial(7) * entry_limit(m, delta, 1)**7
    constant = 24 * height**4
    assert constant % 2 == 0
    return (length - constant.bit_length()) // 56


def parameters():
    for m in (18, 26, 42, 66, 130, 254, 514, 1026, 1794):
        assert m % 4 == 2 and m // 2 > 8
        uniform = max_bits(MINIMUM//m, m, m-1)
        print("m, uniform w", m, uniform)
        for p in (MINIMUM, CHECKPOINT):
            length, delta = divmod(p, m)
            assert gcd(delta, m) == 1
            bits = max_bits(length, m, delta)
            assert bits >= uniform
            print("  p, L, delta, w", p, length, delta, bits)
    assert max_bits(MINIMUM//18, 18, 17) == 329_520
    assert max_bits(CHECKPOINT//18, 18, 17) == 329_595


def dyadic_checks():
    """Test the index condition and the normalized unit at every small odd delta."""
    count = 0
    for m in range(18, 131, 4):
        ell = m//2
        for delta in range(1, m, 2):
            if gcd(m, delta) != 1:
                continue
            residues = {(-i * delta) % m for i in range(ell)}
            assert len(residues) == ell
            assert not any((i + ell) % m in residues for i in residues)
            assert (-ell * delta) % m == ell
            # In F2[pi]/pi^m, the pi^ell coefficient of (1+pi^ell)u^2
            # is an affine linear function of the nonconstant digits of u.
            for j in range(ell):
                square = 1 if j == 0 else 1 + (1 << (2*j))
                assert ((square ^ (square << ell)) >> ell) & 1
            count += 1
    print("Dyadic index and unit checks", count)


def reduce_scaled(poly, m, delta):
    """Return the integral coefficients of 2^(3 delta) poly mod X^m - 2^(-delta)."""
    result = [0] * m
    for i, coefficient in enumerate(poly.coeffs()):
        wraps, pos = divmod(i, m)
        assert wraps <= 3
        result[pos] += int(coefficient) << ((3 - wraps)*delta)
    return result


def resultant(left, right):
    """Sylvester determinant for two homogeneous binary quadratics."""
    a, b, c = left
    d, e, f = right
    return (a*f - c*d)**2 - (a*e - b*d)*(b*f - c*e)


def verify_elimination(p, m, sign, polys):
    length, delta = divmod(p, m)
    assert m % 4 == 2 and m >= 18 and gcd(delta, m) == 1
    base, modulus = 1 << length, (1 << p) - 1
    amplitude = max(abs(int(c)) for poly in polys for c in poly.coeffs())
    bound = entry_limit(m, delta, amplitude)
    height = factorial(7) * bound**7
    limit = 24 * height**4
    assert limit < base - 1 and max(f.degree() for f in polys) < m
    a, b, c, d = polys
    theta = fmpz_poly([2] + [0]*(m//2-1) + [sign * 2**((delta+1)//2)])
    target = 2 + sign * 2**((p+1)//2)
    assert theta(base) == target
    forms = (a*a - theta*c*c, 2*(a*b - theta*c*d), b*b - theta*d*d)
    columns = []
    x = fmpz_poly([0, 1])
    for i in range(m):
        column = []
        for form in forms:
            block = reduce_scaled(form * x**i, m, delta)
            assert sum(map(abs, block)) <= bound
            column.extend(block)
        columns.append(column)
    # Direct substitution before reduction independently checks all three components.
    for j, form in enumerate(forms):
        value = int(form(base)) * 2**(3*delta) % modulus
        for column in columns:
            reduced = fmpz_poly(column[j*m:(j+1)*m])
            assert int(reduced(base)) % modulus == value
            value = (value << length) % modulus

    if not any(reduce_scaled(a*d - b*c, m, delta)):
        # The first or third coefficient survives for a nonzero singular pair.
        assert int((a*d - b*c)(base)) % modulus == 0
        assert any(int(forms[j](base)) % modulus for j in (0, 2))
        return 0

    constraints = fmpz_mat([[row[j*m-k] for row in columns]
                            for j in (1, 2, 3) for k in (1, 2)])
    kernel, dimension = constraints.nullspace()
    assert dimension == kernel.rank() == m - constraints.rank() >= m - 6
    assert (constraints * kernel).is_zero()
    assert max(abs(v) for v in kernel.entries()) <= factorial(6) * bound**6
    coefficients = fmpz_mat(columns).transpose() * kernel
    assert coefficients.rank() == dimension
    basis = []
    for i in range(dimension):
        assert sum(kernel[k, i] != 0 for k in range(m)) <= 7
        triple = []
        for j in range(3):
            poly = fmpz_poly([coefficients[j*m+k, i] for k in range(m)])
            assert poly.degree() <= m-3 and sum(map(abs, poly.coeffs())) <= height
            assert 3*abs(poly(base))*base**2 < modulus
            triple.append(poly)
        basis.append(triple)

    # One nonzero pair suffices. Verify the determinant independently at X=B.
    for triple in basis[1:]:
        res = resultant(basis[0], triple)
        if res:
            assert sum(map(abs, res.coeffs())) <= limit
            left, right = [[f(base) for f in v] for v in (basis[0], triple)]
            matrix = fmpz_mat([left+[0], [0]+left, right+[0], [0]+right])
            assert matrix.det() == res(base) != 0
            return dimension
    raise AssertionError("Every resultant vanished")


def genuine_roots(p):
    """Lucas-Lehmer supplies a trace and verifies the small prime control."""
    modulus = (mpz(1) << p) - 1
    value = mpz(4)
    for _ in range(p-4):
        square = value*value
        value = ((square & modulus) + (square >> p) - 2) % modulus
    rho = mpz(1) << ((p+1)//2)
    first = (value*value - 2) % modulus
    assert first in (rho, modulus-rho) and (first*first - 2) % modulus == 0
    other = rho * invert(value, modulus) % modulus
    roots = {value, modulus-value, other, modulus-other}
    assert len(roots) == 4
    for root in roots:
        assert (root*root - 2) % modulus in (rho, modulus-rho)
    return roots


def check_ratios(p, m, roots, polys):
    """Independent check by nearest rational approximation on genuine roots."""
    base, modulus = 1 << (p//m), (mpz(1) << p) - 1
    a, b, c, d = [mpz(int(f(base))) for f in polys]
    assert (a*d - b*c) % modulus
    for root in roots:
        # A root would force s = z*t modulo M. With t nonzero,
        # |z/M - k/t| <= B/M for some integer k and |t| <= B.
        assert (a-c*root) % modulus
        z = (d*root-b) * invert(a-c*root, modulus) % modulus
        value = mpq(z, modulus)
        assert abs(value - value.limit_denominator(base)) > mpq(base, modulus)


def controls():
    rng = Random(1879)
    p0 = 23209
    roots = genuine_roots(p0)
    count = singular = checks = vectors = 0
    for p, m in ((p0, 18), (46811, 26), (100003, 42)):
        def sample():
            return fmpz_poly([rng.randint(-3, 3) for _ in range(m)])

        one, zero = fmpz_poly([1]), fmpz_poly([])
        a, b, c, d = sample(), sample(), sample(), sample()
        families = [(one, zero, zero, one), (a, b, zero, one), (a, b, c, d),
                    (a, 2*a, c, 2*c), (zero, b, zero, d)]
        for i, polys in enumerate(families):
            for sign in (-1, 1):
                dimension = verify_elimination(p, m, sign, polys)
                assert (dimension == 0) == (i >= 3)
                count += 1
                singular += dimension == 0
                vectors += dimension
            if p == p0 and i < 3:
                check_ratios(p, m, roots, polys)
                checks += len(roots)
    print("Eliminations, singular cases, basis vectors, genuine ratios",
          count, singular, vectors, checks)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    parameters()
    dyadic_checks()
    controls()
    print("CPU seconds", process_time() - start)
