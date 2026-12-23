"""Exact cubic period identities and scalar-component controls on small conductors."""

from collections import Counter
from itertools import combinations
from math import prod
from time import perf_counter

import numpy as np

from cubic_pivot import conj, generator, polynomial, symbol
from cubic_resolvent import norm, product_eis, split_root
from structure import primes_through


UNITS = ((1, 0), (0, 1), (-1, -1))
SPLIT = (7, 13, 19, 31)


def characters(factors, inverse):
    m = prod(factors)
    d = (1, 0)
    labels = [0]*m
    for ell in factors:
        w = split_root(ell)
        if inverse and ell == factors[-1]:
            w = w*w % ell
        d = product_eis(d, generator(ell, w))
        for a in range(m):
            code = symbol(a, ell, w)
            if labels[a] is None or code is None:
                labels[a] = None
            else:
                labels[a] = (labels[a]+code) % 3
    assert norm(d) == m
    # This calculation uses the definition of the Jacobi sum.
    counts = [0, 0, 0]
    for a, code in enumerate(labels):
        other = labels[(1-a) % m]
        if code is not None and other is not None:
            counts[(code+other) % 3] += 1
    assert (counts[0]-counts[2], counts[1]-counts[2]) == d
    return d, labels


def cyclotomic(factors):
    result = np.ones(prod(factors), dtype=np.int64)
    if len(factors) == 2:
        for ell in factors:
            quotient = np.zeros(len(result)-ell+1, dtype=np.int64)
            for i in reversed(range(len(quotient))):
                quotient[i] = result[i+ell-1]
                result[i:i+ell] -= quotient[i]
            assert not np.any(result)
            result = quotient
    assert result[-1] == 1 and len(result)-1 == prod(p-1 for p in factors)
    return result


def reduce_poly(value, phi):
    value = value.copy()
    for i in range(len(value)-len(phi), -1, -1):
        value[i:i+len(phi)] -= value[i+len(phi)-1]*phi
    return value[:len(phi)-1]


def cyclic(a, b):
    m = len(a)
    out = np.convolve(a, b)
    out[:m-1] += out[m:]
    return out[:m]


def check_identities(factors, d, labels, phi):
    m = len(labels)
    periods = np.array([[int(code == j) for code in labels] for j in range(3)],
                       dtype=np.int64)
    mu = (-1)**len(factors)
    total = periods.sum(axis=0)
    total[0] -= mu
    assert not np.any(reduce_poly(total, phi))
    # tau = a + b omega, with chi(-1) = 1.
    a, b = periods[0]-periods[2], periods[1]-periods[2]
    aa, ab, bb = cyclic(a, a), cyclic(a, b), cyclic(b, b)
    check = aa-ab+bb
    check[0] -= m
    assert not np.any(reduce_poly(check, phi))
    first, second = aa-bb, 2*ab-bb
    assert not np.any(reduce_poly(first-d[0]*(a-b)-d[1]*b, phi))
    assert not np.any(reduce_poly(second-d[1]*a+d[0]*b, phi))
    # V = tau^2 + conjugate(tau)^2. Verify the identities in Z[zeta_m].
    v = 2*first-second
    u = 3*periods[0]
    u[0] -= mu
    x = 2*d[0]-d[1]
    assert m < 600 and np.max(np.abs(v)) <= 6*m
    u2 = cyclic(u, u)
    check = u2-v
    check[0] -= 2*m
    assert not np.any(reduce_poly(check, phi))
    check = cyclic(u, v)-m*u
    check[0] -= m*x
    assert not np.any(reduce_poly(check, phi))
    weights = []
    for unit in UNITS:
        t = product_eis(d, conj(unit))
        weights.append(2*t[0]-t[1])
    linear = np.array(weights) @ periods
    assert not np.any(reduce_poly(linear-v, phi))
    den, num = polynomial(d)
    assert den == 4*m and num % 4 == 0
    assert np.max(np.abs(linear)) < 50
    check = cyclic(cyclic(linear, linear), linear)-3*m*m*linear
    check[0] -= m*m*(num//4)
    assert not np.any(reduce_poly(check, phi))
    return linear, u


def monic_gcd(a, b, p):
    """Euclidean algorithm over F_p, with coefficient lists in ascending order."""
    a, b = a % p, b % p
    while True:
        nonzero = np.flatnonzero(b)
        if len(nonzero) == 0:
            return a*pow(int(a[-1]), -1, p) % p
        b = b[:nonzero[-1]+1]
        inverse = pow(int(b[-1]), -1, p)
        for i in range(len(a)-len(b), -1, -1):
            scale = int(a[i+len(b)-1])*inverse % p
            if scale:
                a[i:i+len(b)] -= scale*b
        a, b = b, a[:len(b)-1] % p


def controls(d, labels, phi, v, u, counts):
    m = len(labels)
    den, num = polynomial(d)
    x, y = 2*d[0]-d[1], d[1]
    primes = [p for p in primes_through(127)[2:] if m % p]
    reduced = reduce_poly(v, phi)
    indices = np.arange(m)
    # A change zeta -> zeta^a permutes the coefficients by a^{-1}.
    for p in primes:
        label = labels[p % m]
        roots = [b for b in range(p) if (den*(b**3-3*b)-num) % p == 0]
        us = [b for b in range(p) if (b**3-3*m*b-m*x) % p == 0]
        assert sorted({(b*b*pow(m, -1, p)-2) % p for b in us}) == roots
        assert all((b*(b*b*pow(m, -1, p)-3)-x) % p == 0 for b in us)
        bad = x*y % p == 0
        assert len(roots) == (0 if label else 2 if bad else 3)
        assert np.any(reduced[1:] % p)
        rotated = v[indices*pow(p, -1, m) % m]
        assert np.array_equal(rotated, v) == (label == 0)
        assert (not np.any(reduce_poly(rotated-v, phi) % p)) == (label == 0)
        counts["bad" if bad else "split" if not label else "inert"] += 1
        for b in roots:
            if (b*b-1) % p == 0:
                counts["double"] += 1
                continue
            value = reduced.copy()
            value[0] -= m*b
            component = monic_gcd(phi, value, p)
            assert len(component)-1 == (len(phi)-1)//3
            # On this very factor U must specialize to x/(b-1).
            assert b != 1
            value = u.copy()
            value[0] -= x*pow(b-1, -1, p)
            assert np.array_equal(monic_gcd(phi, value, p), component)
            counts["gcd pairs"] += 1
    for p, q in combinations(primes, 2):
        if not labels[p % m] or labels[p % m] != -labels[q % m] % 3:
            continue
        n = p*q
        assert labels[n % m] == 0
        assert np.array_equal(v[indices*pow(n, -1, m) % m], v)
        assert np.any(reduced[1:] % n)
        # Each factor already had zero roots in the enumeration above.
        counts["cancelling pairs"] += 1


def main():
    counts = Counter()
    start = perf_counter()
    for size in (1, 2):
        for factors in combinations(SPLIT, size):
            phi = cyclotomic(factors)
            for inverse in range(size):
                d, labels = characters(factors, inverse)
                v, u = check_identities(factors, d, labels, phi)
                controls(d, labels, phi, v, u, counts)
                counts["characters"] += 1
    print("periods", dict(counts), "seconds", perf_counter()-start)


if __name__ == "__main__":
    main()
