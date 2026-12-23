"""Enumerate the zero Fourier row and bound all linear postselections."""

from fractions import Fraction
from math import gcd, prod

import numpy as np

from proth_twist import factor
from proth_unit import jacobi


def check(n):
    fac = factor(n)
    phi = prod(q**(e-1)*(q-1) for q, e in fac.items())
    c = np.zeros(n, dtype=np.int64)
    units = [v for v in range(1, n) if gcd(v, n) == 1]
    for v in units:
        c[(v + pow(v, -1, n)) % n] += jacobi(v, n)

    norm = int(c @ c)
    expected = prod(2 * q**(e-1) * (e*(q-1)-1) for q, e in fac.items())
    assert norm == expected
    assert Fraction(norm, n*phi) <= Fraction(2**sum(fac.values()), n)

    # The negative FFT convention conjugates the amplitudes.
    weights = abs(np.fft.fft(c))**2 / n
    roots = [x for x in range(1, n) if x*x % n == 1]
    root_mask = np.zeros(n, dtype=np.int64)
    root_mask[roots] = 1
    root_weights = abs(np.fft.fft(root_mask)[(2*np.array(units)) % n])**2
    assert np.max(abs(weights[units] - root_weights)) < 1e-8
    assert abs(sum(weights) - norm) < 1e-8
    score = np.dot(weights[units], np.cos(8*np.pi*np.array(units)/n)) / norm
    predicted = prod(q-4 if e == 1 else q**(e-1)*(q-1) for q, e in fac.items())
    assert abs(score - predicted/norm) < 1e-10
    if n in fac:
        assert abs(score - (n-4)/(2*(n-2))) < 1e-10
    elif len(fac) >= 2:
        assert abs(score) <= .25 + 1e-10
    return phi


def linear(n):
    """Independent 2-D measurement, all primitive projections at small n."""
    v = [i for i in range(1, n) if gcd(i, n) == 1]
    state = np.zeros((n, n))
    for x in v:
        state[x, pow(x, -1, n)] = jacobi(x, n)
    weights = abs(np.fft.fft2(state))**2 / (n*n*len(v))
    assert abs(weights.sum() - 1) < 1e-10
    fac = factor(n)
    cap = 2**sum(fac.values()) / n
    l2 = prod((1 + 2/(q-1) + 3/(q-1)**2)**e for q, e in fac.items())
    a, b = np.indices((n, n))
    checked = 0
    for i in range(n):
        for j in range(n):
            if gcd(i, j, n) != 1:
                continue
            bins = ((i*a + j*b) % n).ravel()
            masses = np.bincount(bins, weights=weights.ravel(), minlength=n)
            assert masses.max() <= cap + 1e-10
            assert n * (masses @ masses) <= l2 + 1e-10
            checked += 1
    return checked


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    cases = range(17, 1000, 24)
    print("Proth residue cases and unit readings", len(cases), sum(check(n) for n in cases))
    extra = (9, 25, 27, 49, 81, 121, 125, 343, 625, 1225, 3125)
    print("additional cases and units", len(extra), sum(check(n) for n in extra))
    print("primitive projections", sum(linear(n) for n in (9, 15, 17, 25, 27, 35, 41, 45, 49)))
    count = 332_192_839 // 30
    print("negative exponent for any primitive projection", 332_192_807 - count)
    # Bound exp(x)-1 by x/(1-x) for the chi-squared estimate.
    x = count * (Fraction(2, 2**30) + Fraction(3, 2**60))
    assert x / (1-x) < 4*Fraction(73, 1000)**2
