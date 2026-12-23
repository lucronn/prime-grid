"""Test the sparse anti-diagonal ranks and Frobenius reduction of edge conditions."""

from itertools import combinations, product
from math import comb
from random import Random

from flint import nmod_mat, nmod_poly

from gfn_hasse_bands import forms


def check_matrix(p, n, terms, basis):
    matrix = nmod_mat(n, n, p)
    for lag, index, coefficient in terms:
        matrix += basis[index]*coefficient
    lag = max(term[0] for term in terms)
    m = len(terms)
    rank = matrix.rank()
    pairs = min(lag-1, 2*n-lag+1) if lag else 0
    support = 0
    for row in range(n):
        width = sum(bool(matrix[row, j]) for j in range(n))
        assert width <= 2*m
        support += width > 0
    assert support <= 2*m*rank
    assert support >= pairs//2-2*(m-1)
    assert rank >= (n-lag)//2
    # Count the occupied anti-diagonal after lower lags meet it.
    surviving = sum(bool(matrix[i-1, lag-i-1]) for i in range(1, n+1)
                    if 1 <= lag-i <= n)
    assert surviving >= pairs//2-2*(m-1)
    return surviving < pairs//2


def rank_checks():
    rng = Random(20261223019)
    checks = below = 0
    for p, n in ((5, 6), (13, 19), (17, 36)):
        basis = list(forms(n+1, 2*n, p))
        lags = [lag for lag in range(2*n+1) for _ in range(1+(lag % 2 == 0))]
        assert len(basis) == len(lags)
        if p == 5:
            selections = (tuple(zip(indices, weights, strict=True))
                          for m in (1, 2) for indices in combinations(range(len(basis)), m)
                          for weights in product(range(1, p), repeat=m))
        else:
            selections = [[(j, rng.randrange(1, p)) for j in rng.sample(range(len(basis)), m)]
                          for m in (1, 2, 3, 6) for _ in range(24)]
        for selection in selections:
            terms = [(lags[i], i, scale) for i, scale in selection]
            below += check_matrix(p, n, terms, basis)
            checks += 1
    assert below > 0
    print("Sparse combinations, anti-diagonals below naive half count", checks, below)


def edge(p, k, s):
    """The observation modulo Q uses argument X and all orders below p."""
    y = nmod_poly([0, 1], p)
    q = y**3*(y-1)**2*(y+2)**2
    unit = (y-1)*(y+2)
    symmetric = unit*unit.reverse(2)
    assert q.degree() < p and s >= p and s+2*q.degree() < k
    true = (1+y)**(2*k)
    prefix = nmod_poly([comb(2*j, j)*pow(-4, -j, p) % p for j in range(s+1)], p)
    modulus = y**(s+1)
    inverse = symmetric.inverse_series_trunc(s+1)
    low = symmetric*((prefix-true)*inverse % modulus)
    assert not low[0] and low[1]
    change = low+low.reverse(2*k)
    assert change % q and not change.pow_mod(p, q)
    center = (symmetric*(1+y**4)).left_shift(k-4)
    assert center[k] and center == center.reverse(2*k)
    for target in (0, 2, p-1):
        scale = (target-int(true[k]))*pow(int(center[k]), -1, p) % p
        v = true+change+scale*center
        assert v == v.reverse(2*k) and v[k] == target and v % modulus == prefix
        assert not (v-true).pow_mod(p, q)
        ordinary = v*v
        reflected = nmod_poly([int(c)*(-1)**i for i, c in enumerate(v.coeffs())], p)
        both = v*reflected
        for j in range(s+1):
            assert ordinary[j] == (-1)**j % p
            assert both[j] == (reflected[j//2] if j % 2 == 0 else 0)
        difference = v-true
        xrow = [0]*(difference.degree()*p+1)
        xrow[::p] = [int(c) for c in difference.coeffs()]
        jet = (1+y)**((p-1)//2)*nmod_poly(xrow, p)
        for j in range(p):
            assert not jet % q
            jet = jet.derivative()
    print("Local p, k, imposed edge length, quotient degree, targets", p, k, s+1, q.degree(), 3)


def budget(k, m, t, guard):
    width = 8*m*(m+t+1)+4*m+4
    if guard:
        assert 4*k//1000 > width
        s = 0
    else:
        s = 0
        for _ in range(m):
            s = 2*s+width
        assert s == ((1 << m)-1)*width
    n = k-s-1
    assert n >= 2*width and (width//2-2*m)//(2*m) >= 2*m+2+2*t
    assert (n-n//2)//2 >= 2*m+2+2*t
    print("k, m, t, edge guard, worst prefix, n minus 2B", k, m, t, guard, s, n-2*width)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable rank checks")
    rank_checks()
    edge(13, 51, 18)
    edge(17, 65, 32)
    edge(29, 93, 35)
    for k, m, guarded in ((1 << 40, 20, 20_000), (442_688_211_600 << 42, 60, 1_000_000_000)):
        budget(k, m, 2048, False)
        budget(k, guarded, 2048, True)
