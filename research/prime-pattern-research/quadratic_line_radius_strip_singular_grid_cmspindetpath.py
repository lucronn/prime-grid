"""Signed hyperbola divisors on a single continued-fraction cycle."""

from collections import Counter
from itertools import product
from math import gcd, isqrt, prod

from quadratic_line_radius_strip_singular_grid_cmspindivstrip import chi
from quadratic_line_radius_strip_singular_grid_cmspinjoin import spin
from quadratic_line_radius_strip_singular_grid_cmspinpanels import log_table
from quadratic_line_radius_strip_singular_grid_cmspintail import divisors, factors


def one_edge(d, e, z):
    change = d-e-2*z
    assert change
    if change > 0:
        return change, e, z+e
    return d, -change, z-d


def cycle(k, stats):
    determinant = 2 << k
    m = 2*determinant**2
    radius = isqrt(m)
    start = 1, m-radius**2, -radius
    d, e, z = start
    terms, grouped = Counter(), Counter()
    runs = additions = 0
    while True:
        runs += 1
        backwards = d-e-2*z > 0
        h, w = (e, -z) if backwards else (d, z)
        steps = (radius+w)//h
        assert w+h > radius and steps >= 1
        if h % 2 and h*h < m:
            bound = isqrt(m-h*h-1)
            first = -bound+(w+bound) % h
            for signed in range(first, bound+1, h):
                if signed % 4 == 1:
                    grouped[signed, h] += 1
        for _ in range(steps):
            assert d*e+z*z == m
            if z % 4 == 1 and d < e:
                terms[z, d] += 1
                stats["first orientation"] += 1
            if z % 4 == 3 and d > e:
                terms[-z, e] += 1
                stats["second orientation"] += 1
            d, e, z = one_edge(d, e, z)
            additions += 1
            assert additions < 40*determinant**2
        end = w-steps*h
        other = (m-end*end)//h
        expected = (other, h, -end) if backwards else (h, other, end)
        assert (d, e, z) == expected
        assert (d-e-2*z > 0) != backwards
        if (d, e, z) == start:
            break
    assert terms == grouped
    assert additions > determinant and runs*(k+3) > determinant
    stats["additions"] += additions
    stats["runs"] += runs
    return terms


def check(k, stats):
    m = 8 << (2*k)
    terms = cycle(k, stats)
    labels = [x if x % 4 == 1 else -x for x in range(1, isqrt(m)+1, 2)]
    trial = Counter((z, h) for z in labels for h in divisors(m-z*z) if h*h < m-z*z)
    assert terms == trial
    primitive = Counter()
    for signs in product((-1, 1), repeat=k):
        u, z, v = spin(signs, False)
        primitive[z] += gcd(u, v) == 1
        stats["words"] += 1
    full, first, reversed_sign = Counter(), Counter(), Counter()
    for z, h in terms:
        n = m-z*z
        if n % 5 not in (2, 3):
            continue
        common = gcd(h, n//h)
        weight = chi(h)*prod(1-chi(p) for p, _ in factors(common))
        full[z] += weight
        if h % 8 == 1:
            first[z] += weight
            reversed_sign[z] += weight
        else:
            assert h % 8 == 7
            reversed_sign[-z] += weight
        stats["common"] += common > 1
    logs = log_table(k+1)
    for z in labels:
        assert full[z] == primitive[z]
        stats["labels"] += 1
        stats["lost orientation"] += first[z] != primitive[z]
        stats["wrong sign"] += reversed_sign[z] != primitive[z]
    for j in range(1, k+2):
        parents = 1 << (j-1)
        stride = 2 << j
        direct, path = Counter(), Counter()
        for z in labels:
            address = logs[z % (8 << k)]
            parent = address % parents
            direct[parent] += (1-2*(address//parents % 2))*primitive[z]
            i = (z-pow(5, parent, 2*stride))//stride
            path[parent] += (1-2*(i % 2))*full[z]
        assert direct == path
        stats["parents"] += parents


if __name__ == "__main__":
    for lo, hi in ((2, 6), (7, 10)):
        total = Counter()
        for height in range(lo, hi+1):
            check(height, total)
        print(lo, hi, dict(total))
