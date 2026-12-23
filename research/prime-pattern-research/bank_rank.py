"""Small exact determinant norms and height caps for fitted short-bank answers."""

from fractions import Fraction
from itertools import combinations, product
from math import factorial, gcd, prod

import numpy as np

from cubic_lift import determinant as det3
from cubic_period import characters
from cubic_pivot import conj, sample
from cubic_resolvent import norm, product_eis
from dyadic import N_BITS
from eta import BOUND
from literal_check import determinant
from quotient_rank import affine_rows
from signed_matrix import determinant as det2
from signed_root import pivots
from structure import primes_through


def scalar_det(rows):
    if len(rows) == 1:
        return rows[0][0]
    if len(rows) == 2:
        return det2(*rows)
    return det3(rows)


def bareiss(matrix):
    try:
        return determinant(matrix)
    except StopIteration:
        # literal_check.determinant assumes a nonzero pivot exists in every column.
        return 0


def coefficients(values):
    """Recover integer coefficients from forward differences at consecutive integers."""
    out = [0]*len(values)
    falling = [1]
    for i in range(len(values)):
        coeff, remainder = divmod(values[0], factorial(i))
        assert not remainder
        for j, x in enumerate(falling):
            out[j] += coeff*x
        falling = [x-i*y for x, y in zip([0]+falling, falling+[0])]
        values = [y-x for x, y in zip(values, values[1:])]
    return out


def resultant(f, g):
    """Sylvester determinant with the declared degrees even if g loses a leading term."""
    rows = []
    for poly, count in ((f, len(g)-1), (g, len(f)-1)):
        for i in range(count):
            rows.append([0]*i+poly[::-1]+[0]*(count-1-i))
    return bareiss(rows)


def iterated(equations, pairs):
    def eliminate(count, tail):
        if not count:
            rows = [[u-x*v for u, v in zip(a, b)] for x, (a, b) in zip(tail, pairs)]
            return scalar_det(rows)
        degree = prod(len(f)-1 for f in equations[:count-1])
        values = [eliminate(count-1, (x,)+tail) for x in range(degree+1)]
        return resultant(equations[count-1], coefficients(values))
    return eliminate(len(equations), ())


def companion(f):
    """Multiplication by the root times the leading coefficient in the power basis."""
    matrix = np.zeros((len(f)-1, len(f)-1), dtype=object)
    for i in range(len(f)-2):
        matrix[i+1, i] = f[-1]
    matrix[:, -1] = [-x for x in f[:-1]]
    return matrix


def tensor_norm(equations, pairs):
    degrees = [len(f)-1 for f in equations]
    width = prod(degrees[1:])
    a = np.zeros((width, width), dtype=object)
    b = np.zeros_like(a)
    for bits in product(range(2), repeat=len(pairs)):
        coefficient = scalar_det([pair[bit] for pair, bit in zip(pairs, bits)])
        matrix = np.array([[coefficient*(-1)**sum(bits)]], dtype=object)
        for f, bit in zip(equations[1:], bits[1:]):
            factor = companion(f) if bit else f[-1]*np.eye(len(f)-1, dtype=object)
            matrix = np.kron(matrix, factor)
        if bits[0]:
            b += matrix
        else:
            a += matrix
    # The first norm is (-B)^d F(-A/B) as a homogeneous polynomial.
    f = equations[0]
    out = f[-1]*np.eye(width, dtype=object)
    power = np.eye(width, dtype=object)
    for coeff in reversed(f[:-1]):
        power = power @ (-b)
        out = out @ a+coeff*power
    value = bareiss(out.tolist())
    scale = prod(poly[-1]**(prod(degrees)-prod(degrees)//degree)
                 for poly, degree in zip(equations[1:], degrees[1:]))
    result, remainder = divmod(value, scale)
    assert not remainder
    return result


def check(equations, pairs):
    norm_value = iterated(equations, pairs)
    assert norm_value == tensor_norm(equations, pairs)
    return norm_value


def trace_equation(ell):
    a, b = characters((ell,), 0)[0]
    return [-(2*a-b)**2, 0, 9*ell, 0, -6*ell, 0, ell]


def roots_mod(f, p):
    result = []
    for x in range(p):
        value = 0
        for c in reversed(f):
            value = (x*value+c) % p
        if not value:
            result.append(x)
    return result


def controls():
    forms = [(((1,), (1,)),), (((1, 0), (0, 1)),)*2, affine_rows()]
    scalars = [[-1, 0, 7], [-1, 0, 0, 13], [-1, 0, 0, 0, 19]]
    traces = [trace_equation(ell) for ell in (7, 13, 19)]
    for label, equations in (("reciprocal scalar", scalars), ("trace", traces)):
        for dimension, pairs in enumerate(forms, 1):
            value = check(equations[:dimension], pairs)
            assert value
            print(label, dimension, "norm bits", abs(value).bit_length())
    assert check([traces[0]]*2, forms[1]) == 0
    # Project the rows (u_i-1, p, 1) and (1, 0, 0) onto the first two columns.
    # The full vector z=(1,0,1) realizes u_i; the projection has a nonunit minor.
    hits = []
    for p in primes_through(10_000):
        if p <= 19 or p % 12 != 1:
            continue
        if any(pow(f[-1], (p-1)//(len(f)-1), p) != 1 for f in scalars):
            continue
        roots = [roots_mod(f, p) for f in scalars]
        if all(len(xs) == i+2 for i, xs in enumerate(roots)):
            hits.append((p, [xs[0] for xs in roots]))
            if len(hits) == 2:
                break
    assert len(hits) == 2
    (p, first), (q, second) = hits
    n = p*q
    fitted = [u+p*((v-u)*pow(p, -1, q) % q) for u, v in zip(first, second)]
    for f, u in zip(scalars, fitted):
        assert sum(c*u**j for j, c in enumerate(f)) % n == 0
    for dimension in (1, 2, 3):
        pairs = [((u,)+tuple(int(i == j) for j in range(1, dimension)), (1,)+(0,)*(dimension-1))
                 for i, u in enumerate(fitted[:dimension])]
        value = check(scalars[:dimension], pairs)
        assert value and value % n == 0
    pairs = [((u-1, p), (1, 0)) for u in fitted[:2]]
    value = check(scalars[:2], pairs)
    assert value and value % n == 0 and gcd(p, n) == p
    print("planted", p, q, n, fitted, "nonunit coordinate minor", p)
    assert (31*26**2-1) % 55 == (1-26)*11 % 55 == 0
    assert check([[-1, 0, 31]], forms[0]) == 30
    print("nonunit denominator counterexample", 55, 11, 26, 30)


def bank():
    norms = []
    adjustments = [(1, 0)]
    for _, _, anchor in pivots():
        adjustments.extend((anchor, conj(anchor)))
    assert len(adjustments) == 37
    for ell, _, a in sample():
        assert BOUND < ell < 2**192 and gcd(ell, 6) == 1 and norm(a) == ell
        assert any(ell % p and pow(ell, (p-1)//gcd(6, p-1), p) != 1
                   for p in primes_through(257))
        norms.append(ell)
        for b in adjustments:
            u, v = product_eis(a, b)
            assert gcd(ell, norm(b)*(2*u-v)*v) == 1 and norm((u, v)) < 163*2**192
    assert all(gcd(x, y) == 1 for x, y in combinations(norms, 2))
    print("certified private norm tests", len(norms), len(norms)*len(adjustments))


def log_upper(n):
    return Fraction((n**1024).bit_length(), 1024)


def size_bound(rows, height, degree, torus):
    if torus:
        row = height+log_upper(3*rows)/2+(192+log_upper(163))/6
    else:
        row = height+log_upper(2*rows)/2+Fraction(192*max(1, degree-2), degree)
    return rows*degree**rows*row


def budgets():
    for degree, torus in [(a, False) for a in (2, 3, 4, 5, 6, 8, 16, 32, 64)]+[(6, True)]:
        rows = 1
        while size_bound(rows+1, 128, degree, torus) < N_BITS-1:
            rows += 1
        maximum = int(128+(N_BITS-1-size_bound(rows, 128, degree, torus))/(rows*degree**rows))
        assert size_bound(rows, maximum, degree, torus) < N_BITS-1
        print("torus" if torus else "scalar", degree, "rows, max H, upper bits",
              rows, maximum, float(size_bound(rows, maximum, degree, torus)))
    for torus, a in ((True, 6), (False, 2)):
        for separate in (False, True):
            degree = 0
            while True:
                d = 2*(degree+2) if separate else degree+3
                if size_bound(d, 192*(degree+1), a, torus) >= N_BITS-1:
                    break
                degree += 1
            print("torus, rational, excluded univariate degree", torus, separate, degree)


if __name__ == "__main__":
    budgets()
    controls()
    bank()
