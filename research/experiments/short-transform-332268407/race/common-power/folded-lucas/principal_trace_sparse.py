"""Small checks for sparse Lucas trace operations and odd-power challenges."""

from itertools import combinations, product
from math import comb

import numpy as np
from flint import ctx, nmod_poly


def rational_maps(q, degree):
    """Classify all nonconstant univariate blocks at this degree."""
    forms = []
    for coeff in product(range(q), repeat=degree+1):
        poly = nmod_poly(list(coeff), q)
        if poly:
            doubled = nmod_poly([coeff[i//2] if i%2 == 0 else 0
                                 for i in range(2*degree+1)], q)
            forms.append((poly, doubled, poly*poly))

    count = 0
    hits = []
    for den, den_doubled, den_squared in forms:
        if den.leading_coefficient() != 1:
            continue
        for num, num_doubled, num_squared in forms:
            if max(num.degree(), den.degree()) == 0 or num.gcd(den).degree():
                continue
            count += 1
            if num_doubled * den_squared == den_doubled * (num_squared - 2*den_squared):
                hits.append((num, den))
    x = nmod_poly([0, 1], q)
    expected = [(x**(2*j)+1, x**j) for j in range(1, degree//2+1)]
    assert len(hits) == len(expected) and all(pair in hits for pair in expected)
    print("Field, degree, nonconstant rational maps, compatible", q, degree, count, len(hits))


def two_inputs():
    """Expand both sides for every Laurent polynomial on a 3 by 3 grid."""
    exponents = list(product((-1, 0, 1), repeat=2))
    count = hits = 0
    for coeff in product(range(3), repeat=len(exponents)):
        if not any(c for pos, c in zip(exponents, coeff) if pos != (0, 0)):
            continue
        count += 1
        diff = [0]*25
        diff[12] = -2
        for (x, y), a in zip(exponents, coeff):
            diff[12+10*x+2*y] -= a
            for (u, v), b in zip(exponents, coeff):
                diff[12+5*(x+u)+y+v] += a*b
        if all(n%3 == 0 for n in diff):
            assert coeff == coeff[::-1] and sum(coeff) == 2
            hits += 1
    assert (count, hits) == (3**9-3, 4)
    print("Nonconstant bivariate Laurent polynomials, compatible", count, hits)


def multiply(x, y, prime):
    """Quadratic arithmetic in coordinates 1, sqrt(3)."""
    a, b = x
    c, d = y
    return np.array([(a*c+3*b*d)%prime, (a*d+b*c)%prime])


def mobius_check(p, start, lag, size):
    """Fit all fractional linear maps that could hit at least three points."""
    prime = (1 << p)-1
    assert 4*size*(1 << lag) <= 1 << (p-start)
    z = np.array([2, 1])
    for _ in range(start):
        z = multiply(z, z, prime)
    ratio = multiply(z, z, prime)
    points = []
    for _ in range(size):
        points.append(z)
        z = multiply(z, ratio, prime)
    x = np.array(points).T
    y = 2*x[0] % prime
    powers = x.copy()
    for _ in range(lag):
        y = (y*y-2) % prime
        powers = multiply(powers, powers, prime)
    assert np.array_equal(y, 2*powers[0] % prime)
    assert len(set(y)) == size

    # Matching the cross ratios of the input and output triples avoids
    # division and permits arbitrary coefficients in the quadratic extension.
    triples = np.array(list(combinations(range(size), 3)))
    maximum = pairs = 0
    for first in range(0, len(triples), 128):
        i, j, k = triples[first:first+128].T
        left = multiply(x[:, None, :] - x[:, i, None],
                        (x[:, j]-x[:, k])[:, :, None], prime)
        right = multiply(x[:, None, :] - x[:, k, None],
                         (x[:, j]-x[:, i])[:, :, None], prime)
        left *= (y-y[k, None]) * (y[j]-y[i])[:, None] % prime
        right *= (y-y[i, None]) * (y[j]-y[k])[:, None] % prime
        hits = np.all((left-right) % prime == 0, axis=0)
        assert np.all(hits.sum(axis=1) >= 3)
        maximum = max(maximum, int(hits.sum(axis=1).max()))
        for gap in range(1, size):
            same = hits[:, :-gap] & hits[:, gap:]
            pairs = max(pairs, int(same.sum(axis=1).max()))
    assert pairs <= 4 and comb(maximum, 2) <= 4*(size-1)
    print("p, start, lag, odd inputs, fitted triples, max hits, max pairs at one gap",
          p, start, lag, size, len(triples), maximum, pairs)


def target():
    lag = 110_000
    size = 1 << 4096
    degree = 1 << 3020
    for p in (332_268_407, 337_223_773):
        count = (p-2)//lag+1
        assert p-(count-1)*lag >= 4098
        print("p, checkpoints, minimum products for 1, 32, 3020 supplied traces",
              p, count, [(count-inputs)*lag for inputs in (1, 32, 3020)])
    # If 2^64 maps jointly cover 2^-472 of the inputs, one map has
    # at least this many hits, contradicting the bound by differences.
    needed = size >> (472+64)
    assert comb(needed, 2) > 4*degree*(size-1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    ctx.threads = 1
    rational_maps(5, 3)
    rational_maps(7, 2)
    two_inputs()
    mobius_check(7, 0, 2, 8)
    mobius_check(13, 2, 4, 32)
    mobius_check(17, 6, 3, 48)
    target()
