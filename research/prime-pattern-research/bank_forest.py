"""Small signed dependency graphs and rational tests of the relation lattice bound."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import factorial, prod

from bank_parameter import BANK, signed
from bank_rank import bareiss
from dyadic import N_BITS


def forest_det(free, parents, hits):
    pressure = [Q(3*hits.count(i)) for i in range(free+len(parents))]
    value = 1
    for j in reversed(range(free, len(pressure))):
        row = parents[j-free]
        p = pressure[j]
        value *= 1+p
        if any(row):
            i = next(i for i, x in enumerate(row) if x)
            assert abs(row[i]) == 2
            pressure[i] += 4*p/(1+p)
    return value*prod(pressure[:free])


def gram(free, parents, hits):
    width = free+len(parents)
    rows = [[-x for x in w]+[1]+[0]*(width-len(w)-1) for w in parents]
    matrix = [[sum(row[i]*row[j] for row in rows) for j in range(width)]
              for i in range(width)]
    for hit in hits:
        matrix[hit][hit] += 3
    return bareiss(matrix)


def choices(width):
    return [row for row in product(range(-2, 3), repeat=width) if sum(map(abs, row)) <= 2]


def tiny_graphs():
    counts = Counter()
    for free in (1, 2):
        for parents in product(choices(free), choices(free+1)):
            forest = all(all(x % 2 == 0 for x in row) for row in parents)
            for hits in combinations_with_replacement(range(free+2), 3):
                volume = gram(free, parents, hits)
                limit = 4**len(parents)*3**free*2**(len(hits)-free)
                assert 0 <= volume <= limit
                counts["graphs"] += 1
                counts["singular"] += volume == 0
                counts["at bound"] += volume == limit
                if forest:
                    assert forest_det(free, parents, hits) == volume
                    counts["forest"] += 1
    print("exact Gram determinants", dict(counts))


def planted():
    # A square, then a quotient. The single free source appears to powers 1, 2, 1.
    n = 127
    z = [11]
    z.append(2*z[0]**2 % n)
    z.append(5*z[1]*pow(z[0], -1, n) % n)
    ds = signed(n, BANK[:3])
    scales = [pow(q, (n+1)//4, n)*pow(x, -1, n) % n for q, x in zip(BANK, z)]
    assert all(((s*x)**2-d) % n == 0 for s, x, d in zip(scales, z, ds))
    right = [Q(2), Q(5)]+[Q(d, s*s) for d, s in zip(ds, scales)]
    cols = [(-2, 1, 2, 0, 0), (1, -1, 0, 2, 0), (0, 1, 0, 0, 2)]
    total = 0
    for a, b in product(range(-3, 4), repeat=2):
        if not (a or b):
            continue
        relation = (-2*(a+b), -2*b, -2*a-b, a, b)
        assert all(sum(x*y for x, y in zip(relation, c)) == 0 for c in cols)
        value = prod(x**y for x, y in zip(right, relation))
        assert value != 1 and (value.numerator-value.denominator) % n == 0
        total += 1
    print("planted relations", total, "modulus", n, "gate scales 2,5, output scales", scales)


def height_power(gates, height, d, pi):
    """Return the 2d-th power of the Blichfeldt/Cauchy height bound."""
    if d % 2:
        half = (d+3)//2
        gamma_sq = Q(factorial(2*half), 4**half*factorial(half))**2*pi
    else:
        gamma_sq = factorial(d//2+1)**2
    weight = gates*height**2+24*(192+2*height)**2
    return (16*weight/(3*pi))**d*gamma_sq*4**gates


def excludes(gates, height, d):
    limit = (N_BITS-2)**(2*d)
    lower = height_power(gates, height, d, Q(355, 113))
    upper = height_power(gates, height, d, Q(333, 106))
    assert lower <= upper
    assert lower > limit or upper < limit
    return upper < limit


def cutoffs():
    for height in (128, 192):
        for gates in (395, 363, 300, 196, 100, 0):
            excluded = [32-d for d in range(1, 33) if excludes(gates, height, d)]
            assert sorted(excluded) == list(range(len(excluded)))
            d = 33-len(excluded)
            power = height_power(gates, height, d, Q(333, 106))
            lo, hi = 0, N_BITS-2
            while lo+1 < hi:
                mid = (lo+hi)//2
                if mid**(2*d) < power:
                    lo = mid
                else:
                    hi = mid
            print("height, gates, min sources, upper bits at last exclusion",
                  height, gates, len(excluded), hi)
        for free in (0, 1):
            gates = next(m for m in range(395, 600) if not excludes(m, height, 32-free))
            print("height, free sources, first open gate count", height, free, gates)


if __name__ == "__main__":
    tiny_graphs()
    planted()
    cutoffs()
