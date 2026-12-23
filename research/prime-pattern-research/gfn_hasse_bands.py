"""Nonlinear central band checks for the squarefree binomial screen."""

from itertools import product
from random import Random

from flint import nmod_mat, nmod_poly

from gfn_hasse_moments import CASES, assemble, candidate, check_jets


def forms(k, b, p):
    """Construct quadratic parts by pairing literal monomials of the outer row."""
    size = k-1
    for lag in range(b+1):
        for alternating in range(2 if lag % 2 == 0 else 1):
            matrix = [[0]*size for _ in range(size)]
            for left in range(1, 2*k):
                right = 2*k+lag-left
                if left == k or right == k or right >= 2*k:
                    continue
                i, j = abs(left-k)-1, abs(right-k)-1
                matrix[i][j] += (-1)**(right*alternating)
            assert matrix == [list(row) for row in zip(*matrix, strict=True)]
            yield nmod_mat(matrix, p)


def ranks():
    rng = Random(20261223018)
    total = 0
    for p, k, b in ((5, 11, 0), (5, 15, 1), (5, 19, 2), (13, 31, 4), (17, 47, 6)):
        family = list(forms(k, b, p))
        count = len(family)
        assert count == b+b//2+2
        if p == 5:
            weights = product(range(p), repeat=count)
        else:
            weights = (tuple(rng.randrange(p) for _ in family) for _ in range(100))
        # One linear restriction sum(v_i)=0 and one alternating sum.
        basis = nmod_mat([[int(i == j)-int(i == j+2) for j in range(k-3)]
                          for i in range(k-1)], p)
        assert basis.rank() == k-3
        for coeffs in weights:
            if not any(coeffs):
                continue
            matrix = nmod_mat(k-1, k-1, p)
            for weight, term in zip(coeffs, family, strict=True):
                if weight:
                    matrix += term*weight
            rank = matrix.rank()
            assert rank >= (k-1-b)//2
            assert (basis.transpose()*matrix*basis).rank() >= rank-4
            total += 1
    print("Quadratic combinations and restricted ranks", total)


def four_entries(linear, square, p):
    """Four entries with prescribed sum and sum of squares."""
    a = linear*pow(2, -1, p) % p
    need = (square*pow(2, -1, p)-a*a) % p
    roots = {x*x % p: x for x in range(p)}
    x = next(x for x in range(p) if (need-x*x) % p in roots)
    y = roots[(need-x*x) % p]
    return (a+x, a-x, y, -y)


def separated(p, q, center, b):
    """Solve lags geometrically without using the rank argument."""
    k = (q-1)//4
    x = nmod_poly([0, 1], p)
    a = (1+x)**((p-1)//2)
    c = center*pow(int(a[(p-1)//4]), -1, p) % p
    v = {0: c, k: 1}
    at = b+1
    for lag in range(1, b+1):
        # Odd lags have one ordinary constraint. Even lags also have an
        # alternating constraint, so use opposite parities at equal weight.
        for parity in range(1 if lag % 2 else 2):
            at += (parity-at) % 2
            v[at] = 1
            v[at+lag] = -pow(2, -1, p) if lag % 2 else pow(4, -1, p)
            at += lag+b+1
    for parity in (0, 1):
        sign = (-1)**parity
        current = [value for j, value in v.items() if j and j % 2 == parity]
        sums = (pow(2, 2*k-1, p)-(c if parity == 0 else 0))*pow(2, -1, p)
        squares = (1+sign*c-(2*c*c if parity == 0 else 0))*pow(4, -1, p)
        values = four_entries(sums-sum(current), squares-sum(x*x for x in current), p)
        for value in values:
            at += (parity-at) % 2
            assert at+b < k
            v[at] = value
            at += b+1
    outer = nmod_poly([v.get(abs(j-k), 0) for j in range(2*k+1)], p)
    assert outer(1) == pow(2, 2*k, p) and outer(-1) == 0
    stride = [0]*(2*k*p+1)
    stride[::p] = [int(z) for z in outer.coeffs()]
    return a*nmod_poly(stride, p)


def full_bands():
    parts = CASES[516]
    n = candidate(516)
    d = (n-1)//2
    b = 4
    w = min(b*p+(p-1)//2 for p, _ in parts)
    x = nmod_poly([0, 1], n)
    true = (1+x)**d
    assert int(true[d//2]) != 2
    actual = true*true
    misses = sum(actual[j] != (-1)**j % n for j in range(d-w, d+w+1))
    assert misses > 0
    for center in (0, 2, n-1):
        row = assemble(n, parts, lambda p, power: separated(p, n//p, center, b))
        assert int(row[d//2]) == center
        check_jets(row, n, 449, 2, large=True)
        neg = nmod_poly([int(z)*(-1)**i for i, z in enumerate(row.coeffs())], n)
        ordinary, paired = row*row, row*neg
        for j in range(d-w, d+w+1):
            assert ordinary[j] == (-1)**j % n
            expected = int(neg[j//2]) if j % 2 == 0 else 0
            assert int(paired[j]) == expected
    print("N, width, genuine square mismatches, imposed matches", n, 2*w+1, misses, 6*(2*w+1))


def thresholds():
    for k in (1 << 40, 442_688_211_600 << 42):
        t = 1 << 34
        b = (2*k+14)//15
        m = b+b//2+2
        assert k >= 7*b+4*t+13
        rank = (k-1-b)//2-2*t
        assert rank >= 2*m+2
        print("Minimum k, trial lag, surplus rank over 2m", k, b, rank-2*m)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable rank and coefficient checks")
    ranks()
    full_bands()
    thresholds()
