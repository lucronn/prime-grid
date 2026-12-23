"""Exact rational pair bounds for four fixed-weight slice couplings."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import comb, perm


N = 2765
n = N+1


def translates(points, v):
    return [{(i+t) % v for i in points} for t in range(v)]


def cyclic():
    v, m = 17, 919
    checks = translates([0, 3, 4, 5, 8], v)+translates([0, 1, 7, 9, 11], v)
    a = translates([0, 2, 5, 8, 10], v)
    b = translates([0, 1, 2, 4, 6, 7, 8], v)
    assert len(set(map(frozenset, checks))) == 34
    assert all(len(c & s) % 2 for c in checks for s in a+b)
    assert all(any(c.isdisjoint(s) for c in checks) for s in combinations(range(v), 4))
    assert 17*(153+1)+146+2 == n and 1+5*153+7+146 == m
    weight = F(v*m, 12*n)
    special = [(set(), 1-weight)]+[(set(range(v))-s, weight/v) for s in a]
    pairs = defaultdict(F)
    for offset in range(1, v):
        shared = 146+153*sum(0 in s and offset in s for s in a)
        shared += sum(0 in s and offset in s for s in b)
        for pattern, prob in special:
            i, j = int(0 in pattern), int(offset in pattern)
            pairs[i, j, shared+int(i+j == 0)] += prob/(v-1)
    return pairs


def simplex(m, t):
    d, r = divmod(t*m-N, t-1)
    assert not r and 1 <= d <= m
    weight = F(t*m, (t-1)*n)
    return {(0, 0, d): 1-weight, (0, 1, d-1): weight/t,
            (1, 0, d-1): weight/t, (1, 1, d-1): weight*(t-2)/t}


def eigen_coefficient(k, l, z, degree):
    return sum((-1)**(degree-a)*comb(degree, a)*
               F(perm(z, a)*perm(l-z, degree-a), perm(k, a)*perm(N-k, degree-a))
               for a in range(degree+1))


def psd(matrix, floor):
    (a, b), (c, d) = matrix
    return a >= floor and d >= floor and (a-floor)*(d-floor) >= b*c


def check(m, t, hits, pairs, floor, norm=None):
    q = F(m, n)
    mass = [1-q, q]
    assert sum(pairs.values()) == 1
    assert all(pairs[j, i, z] == p > 0 for (i, j, z), p in pairs.items())
    assert all(sum(p for (i, j, z), p in pairs.items() if i == a) == mass[a] for a in range(2))
    assert all(0 <= z <= min(m-i, m-j) for i, j, z in pairs)
    radius = max(F(z, m-i)+F(m-j-z, N-m+i) for i, j, z in pairs)
    gap = F(3, 100) if norm else 0
    assert radius < 1 and floor+gap < 0
    degree = 0
    while radius**degree > -(floor+gap):
        matrix = [[F(0), F(0)], [F(0), F(0)]]
        for (i, j, z), probability in pairs.items():
            matrix[i][j] += probability*eigen_coefficient(m-i, m-j, z, degree)/mass[i]
        weights = [mass[i]*perm(m-i, degree)*perm(N-m+i, degree) for i in range(2)]
        assert matrix[0][1]*weights[0] == matrix[1][0]*weights[1]
        if norm and degree > 0:
            assert psd(matrix, -norm) and psd([[-x for x in row] for row in matrix], -norm)
        if degree == 1 and norm:
            for i, j in ((0, 0), (0, 1), (1, 0), (1, 1)):
                matrix[i][j] += gap*weights[j]/sum(weights)
        assert psd(matrix, floor+gap), (m, degree, matrix, floor+gap)
        degree += 1
    print("Excluded, first tail degree, spectral fraction", m, degree, hits/((t-1)*(1-floor)))
    if norm:
        d = (t*m-N)//(t-1)
        assert (1-F(d, m))/(t-1) > norm+F(1, 1000)/q
        assert q < F(2, 5) and q > F(1, 5)
        assert F(1, t)*(1-F(1, t))-F(1, 10000) > F(94, 100)*q*(1-q)*n/N


def audit():
    for m, t, norm in ((1023, 3, F(36, 100)), (573, 5, F(21, 100))):
        floor = 1-F(n, (t-1)*m)-F(12, 10**6)
        check(m, t, 1, simplex(m, t), floor, norm)
    check(697, 5, 1, simplex(697, 5), -F(4, 10000))
    check(919, 17, 5, cyclic(), -F(5, 10000))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable certificate checks")
    audit()
