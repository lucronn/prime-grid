"""Exact sparse Gauss tests and an off-grid collision in characteristic three."""

from itertools import combinations, product
from math import gcd, lcm

from character import jacobi
from structure import primes_through
from swan import common_roots, remainder, trim
from ternary_count import cyclotomic, quotient


def sparse(n, width):
    # Every nonempty support can be translated to contain zero, then
    # scaled to give coefficient one there. Reduce all monomials once.
    gauss = [0]*n
    for x in range(n):
        gauss[x*x % n] += 1
    for sign in (-1, 1):
        shifted = [v % 3 for v in gauss]
        shifted[0] = (shifted[0]-sign) % 3
        divisor = common_roots(cyclotomic(n), trim(shifted))
        degree = len(divisor)-1
        assert 2*degree == len(cyclotomic(n))-1
        columns = []
        column = [1]
        for _ in range(n):
            columns.append(column+[0]*(degree-len(column)))
            column = remainder([0]+column, divisor)
        assert column == [1]
        tests = 0
        for k in range(width):
            for offsets in combinations(range(1, n), k):
                for weights in product((-1, 1), repeat=k):
                    terms = [(1, columns[0])]+[(w, columns[i]) for i, w in zip(offsets, weights)]
                    assert any(sum(w*v[j] for w, v in terms) % 3 for j in range(degree))
                    tests += 1
        print("order, sign, degree, width, supports with coefficients", n, sign, degree, width, tests)


def windows(n, period, pieces):
    rows = [[0]*period for _ in range(pieces)]
    for t in range(n):
        rows[pieces*t//n][t % period] += quotient(gcd(t, n))
    return [[v % 3 for v in row] for row in rows]


def collision():
    p, period, pieces = 23, 5, 12
    step = lcm(9, 3*period*pieces, 8)
    q = next(t for t in primes_through(5000) if t % step == 1)
    n = p*q
    assert n % 72 == p % 72 and quotient(q) == 0
    assert windows(p, period, pieces) == windows(n, period, pieces)
    assert quotient(p) and jacobi(-1, n) == -1
    print("periodic collision", p, q, n, period*pieces)


if __name__ == "__main__":
    for n, width in ((11, 3), (23, 4), (143, 3)):
        sparse(n, width)
    assert 11586**2 <= 2**28 and 2*11585**2 < 2**28
    collision()
