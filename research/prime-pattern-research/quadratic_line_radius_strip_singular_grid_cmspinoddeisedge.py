"""Endpoint sharing in the actual signed theta product, on complete small grids."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import coefficients, factor


def square(u, v):
    return u*u+2*v*v, 2*u*v


def difference(first, second, times=1):
    return first[0]-times*second[0], first[1]-times*second[1]


def target(x, y):
    return 2*x+4*y, 2*x+2*y


def monomials(t, precision):
    height = defaultdict(list)
    exponents = {}
    low_roots = {}
    modulus = 1 << precision
    for a in range(1, isqrt(2*t)+1, 2):
        radius = isqrt(2*t-a*a)
        for b in range(-(radius//2)*2, radius+1, 2):
            size = a*a+b*b
            x = b*b+2*a*b-a*a
            key = (size-1)//4, (x+1)//8
            point = (a, b) if a % 4 == 1 else (-a, -b)
            assert key not in exponents
            exponents[key] = point
            low = size % (2*modulus), x % (2*modulus)
            root = tuple(v % modulus for v in point)
            assert low_roots.setdefault(low, root) == root
            height[size].append((point, x, low))
    assert len(set(low_roots.values())) == len(low_roots)
    return height, exponents


def all_edges(k, d, s, b):
    t, modulus = 1 << k, 1 << d
    stride, step = t >> s, 3*t//(4 << b)
    assert stride % modulus == step % (3*modulus) == 0
    by_height, actual = monomials(t, (k-1)//2)
    raw = factor(t//2-1)
    assert set(actual) == {(u, v) for u, group in raw.items() for v, _ in group}
    grids = defaultdict(list)
    for y in range(t//4, t, 2):
        if y % 3 == 0:
            continue
        expected = coefficients(raw, y)[0]
        found = Counter()
        for second in range(1, 2*y//3+1, 4):
            first = 2*y-3*second
            for (a, h, alow), (c, f, clow) in product(by_height[first], by_height[second]):
                x = (h-3*f)//2
                assert x % 4 == 1 and x % 3 and x*x < 2*y*y
                found[(x-1)//4] += 1
                if (2*y*y-x*x+1) % (2*modulus) != modulus:
                    continue
                u = square(a[0]+a[1], a[1])
                v = square(c[0]-c[1], c[0])
                assert difference(u, v, -3) == target(x, y)
                base = t//4+(y-t//4) % step
                grids[x % stride, base].append(((a, c), (alow, clow), (u, v), x, y))
        assert found == expected
    return grids


def check(k, d, s, b):
    t, modulus, q, bands = 1 << k, 1 << d, 1 << s, 1 << b
    stride, step = t//q, 3*t//(4*bands)
    grids = all_edges(k, d, s, b)
    count = t*t//(4*modulus*q*bands)
    assert len(grids) <= count
    stats = Counter()
    for edges in grids.values():
        stats["edges"] += len(edges)
        slots = Counter((e[3], e[4]) for e in edges)
        stats["cancelled pairs"] += sum(n//2 for n in slots.values())
        endpoints = [term for edge in edges for term in edge[0]]
        stats["matching"] += len(endpoints) == len(set(endpoints))
        for left, right in product(edges, repeat=2):
            dx = left[3]-right[3]
            dy = left[4]-right[4]
            assert dx % stride == dy % step == 0
            shift = target(dx, dy)
            for i, j in product(range(2), repeat=2):
                if left is right and i == j:
                    continue
                stats["incidences"] += 1
                if left[1][i] == right[1][j]:
                    stats["nearby"] += 1
                if left[0][i] == right[0][j]:
                    if i == j:
                        stats["same role"] += 1
                    elif left is right:
                        stats["self"] += 1
                    else:
                        stats["opposite"] += 1
                if i == j:
                    selected = difference(left[2][i], right[2][j])
                    beta = difference(shift, selected, 1 if i == 0 else 3)
                    other = difference(left[2][1-i], right[2][1-i])
                    assert beta == (tuple(3*z for z in other) if i == 0 else other)
                    if beta == (0, 0):
                        stats["zero"] += 1
                        assert stride*stride < 8*t
                else:
                    first, second = (left, right) if i == 0 else (right, left)
                    delta = shift if i == 0 else tuple(-z for z in shift)
                    beta = difference(difference(first[2][0], second[2][1], 3), delta)
                    assert beta == difference(second[2][0], first[2][1], 3)
                    assert (beta[0]-beta[1]) % 4 == 2
        if d >= 4:
            assert stats["self"] == 0
    stats["matching"] += count-len(grids)
    print("Size, grids, results", (k, d, s, b), count, dict(stats))


def production():
    k, d = 166_490_646, 111_490_646
    cutoff = 25
    log_two = Fraction(6931, 10000)
    terms = int(cutoff/log_two)
    bound = Fraction(2*k+16, cutoff)
    for j in range(1, terms+1):
        limit = Fraction(j+1, j)**cutoff
        root_up = isqrt(int(limit))+1
        integral = limit/3+2*root_up+Fraction(9*cutoff, j)
        bound += integral/(cutoff*log_two)
    assert bound < 13_970_000
    assert 16*(2*k+24)**4 < 1 << 120
    precision = 62_745_325
    degree = k+4-2*precision
    exponent = 12+2+k+4+degree+4+24+13_970_000+120-(2*k-d-24-2)
    assert degree == 41_000_000 and exponent < -29_800
    print("Divisor bits, degree bits, failure exponent", float(bound), degree, exponent)


if __name__ == "__main__":
    production()
    for parameters in ((7, 4, 3, 1), (9, 6, 3, 1), (11, 8, 3, 1),
                       (10, 5, 3, 1), (9, 4, 4, 2)):
        check(*parameters)
