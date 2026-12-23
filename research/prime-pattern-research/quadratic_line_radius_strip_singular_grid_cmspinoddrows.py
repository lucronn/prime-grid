"""Project normalized odd-center transformations onto one integer quadratic shell."""

from collections import Counter
from functools import cache
from math import gcd, isqrt, prod

from quadratic_line_radius_strip_singular_grid_cmspinoddneighbor import (
    act, character, neighbors, parity_diff, physical, scale, shell, signed,
)
from quadratic_line_radius_strip_singular_grid_cmspintail import factors

IDENTITY = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def compose(a, b):
    return tuple(act(a, v) for v in b)


def scaled_map(m, matrix):
    return tuple(scale(signed(m), v) for v in matrix)


def projected_row(matrix):
    first, second, third = (physical(v)[1] for v in matrix)
    entries = (second, first-third, 3*first+third-2*second)
    assert all(n % d == 0 for n, d in zip(entries, (4, 4, 20)))
    return entries[0]//4, entries[1]//4, entries[2]//20


@cache
def maps(m, kind):
    if m == 1:
        return frozenset((IDENTITY,))
    p = factors(m)[0][0]
    previous = maps(m//p, kind)
    result = {compose(left, right) for left in neighbors(p, kind) for right in previous}
    if (m//p) % p:
        result.update(scaled_map(p, right) for right in previous)
    return frozenset(result)


def dot(row, coordinates):
    t, b, s = row
    z, x, w = coordinates
    return 2*t*z+b*x+5*s*w


def primitive_count(m):
    return prod((p-character(-10, p))*p**(e-1) for p, e in factors(m))


def row_count(m):
    return prod(1+(p-character(-10, p))*((p**e-1)//(p-1)) for p, e in factors(m))


def direct_rows(m, kind):
    rep = (1, 1, 1) if kind else (1, 5, 1)
    radius = isqrt(m*m//5)
    for s in range(-radius, radius+1):
        limit = isqrt((m*m-5*s*s)//2)
        for t in range(-limit, limit+1):
            square = m*m-5*s*s-2*t*t
            b = isqrt(square)
            if b*b != square:
                continue
            for x in {b, -b}:
                row = t, x, s
                if dot(row, rep) % 4 == 1:
                    yield row


def verify(m, kind, stats):
    matrices = maps(m, kind)
    expected_maps = prod(1+(p+1)*((p**e-1)//(p-1)) for p, e in factors(m))
    assert len(matrices) == expected_maps
    rows = Counter(projected_row(a) for a in matrices)
    expected = set(direct_rows(m, kind))
    assert set(rows) == expected and len(rows) == row_count(m) >= m
    assert sum(gcd(*r) == 1 for r in rows) == primitive_count(m)
    for row, multiplicity in rows.items():
        c = gcd(*row)
        assert m % c == 0
        assert multiplicity == prod(1+2*e for p, e in factors(c) if character(-10, p) == 1)
        assert multiplicity % 2 and (c > 1 or multiplicity == 1)
        stats["nontrivial multiplicities"] += multiplicity > 1
    p = factors(m)[0][0] if m > 1 else 1
    if p > 1 and m % (p*p) == 0:
        raw = Counter(compose(a, b) for a in neighbors(p, kind) for b in maps(m//p, kind))
        stats["backtrack errors"] += parity_diff(raw, Counter(matrices))
        assert set(raw) == matrices
    stats["matrices"] += len(matrices)
    stats["rows"] += len(rows)
    stats["multipliers"] += 1
    y = 2 if kind else 4
    source = [physical(v) for v in shell(y)]
    actual = Counter(physical(v)[1] for v in shell(y*m))
    projected = Counter()
    primitive = Counter()
    for row in expected:
        for v in source:
            x = dot(row, v)
            assert x % 4 == 1
            projected[x] += 1
            if gcd(*row) == 1:
                primitive[x] += 1
    scalar = Counter(signed(m)*v[1] for v in source)
    assert not parity_diff(projected, actual)
    stats["omit content"] += parity_diff(primitive, actual)
    stats["scalar only"] += parity_diff(scalar, actual)
    stats["matched coordinates"] += len(projected.keys() | actual.keys())
    for mask in (1, 3*5*7*11*13*17):
        for bits in (3, 6, 9):
            def bins(histogram):
                result = Counter()
                for x, value in histogram.items():
                    n = 2*(y*m)**2-x*x
                    if n % 5 in (2, 3) and gcd(mask, n) == 1:
                        result[x % (1 << bits)] += value
                return result
            exact, got = bins(actual), bins(projected)
            assert not parity_diff(exact, got)
            stats["masked bins"] += len(exact.keys() | got.keys())


if __name__ == "__main__":
    for low, high in ((1, 39), (41, 99)):
        stats = Counter()
        for m in range(low, high+1, 2):
            if m % 5:
                for kind in (0, 1):
                    verify(m, kind, stats)
        print(low, high, dict(stats))
