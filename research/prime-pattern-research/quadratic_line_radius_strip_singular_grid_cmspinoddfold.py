"""Primitive dual dyadic rows, unique descent and comparison at every split."""

from collections import Counter
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddneighbor import (
    parity_diff, physical, shell,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddrows import direct_rows, row_count
from quadratic_line_radius_strip_singular_grid_cmspintail import divisors


def pair(row, v):
    a, b, c = row
    z, x, w = v
    assert (b*x+5*c*w) % 2 == 0
    return a*z+(b*x+5*c*w)//2


def pull(row, e, sign):
    a, b, c = row
    return (sign*(a-(b+5*c)//2), e*(-a+(3*b-5*c)//2), e*(a+(b+c)//2))


def descend(row, sign):
    a, b, c = row
    e = 1 if (b-5*c-2*sign*a) % 8 == 0 else -1
    nums = (2*sign*a-e*(b-5*c), -2*sign*a+e*(3*b+5*c), -2*sign*a+e*(c-b))
    assert all(value % 8 == 0 for value in nums)
    prior = tuple(value//8 for value in nums)
    assert pull(prior, e, sign) == row
    return prior, e


def direct(m, level, sign):
    bound = 4*(m << level)**2
    rep = (1, 1, 1) if sign == -1 else (1, 5, 1)
    top = isqrt(bound//5)
    for c in range(-top+(top+1) % 2, top+1, 2):
        edge = isqrt((bound-5*c*c)//2)
        for a in range(-edge+(edge+1) % 2, edge+1, 2):
            square = bound-5*c*c-2*a*a
            root = isqrt(square)
            if root*root == square:
                for b in (root, -root):
                    row = (a, b, c)
                    if pair(row, rep) % 4 == 1:
                        yield row


def rows_at_level(m, level, sign, stats):
    rows = {(2*t, 2*b, 2*s) for t, b, s in direct_rows(m, 1)}
    for i in range(level):
        source = rows
        sigma = sign if i == level-1 else 1
        edges = {pull(row, e, sigma): (row, e) for row in source for e in (-1, 1)}
        rows = set(edges)
        assert len(rows) == 2*len(source)
        for row, prior in edges.items():
            assert descend(row, sigma) == prior and (row[1]+row[2]) % 8 == 4
        stats["edges"] += len(rows)
    raw = set(direct(m, level, sign))
    stats["wrong orientation"] += len(raw-rows)
    assert {row for row in raw if (row[1]+row[2]) % 4 == 0} == rows
    assert len(rows) == row_count(m) << level
    stats["rows"] += len(rows)
    return rows


def compare(m, level, center, rows, stats):
    target = (m << level)*center
    source = [physical(v) for v in shell(center)]
    reference = Counter(physical(v)[1] for v in shell(target))
    projected = Counter()
    missing = Counter()
    for row in rows:
        _, e = descend(row, -1 if center % 4 else 1)
        for v in source:
            x = pair(row, v)
            assert x % 4 == 1
            projected[x] += 1
            if e == 1:
                missing[x] += 1
    assert not parity_diff(projected, reference)
    stats["splits"] += 1
    stats["signed coordinates"] += len(projected.keys() | reference.keys())
    stats["missing branch"] += parity_diff(missing, reference)
    masks = (1, 3*5*7*11*13*17)
    for mask in masks:
        def bins(values):
            totals = Counter()
            for x, count in values.items():
                n = 2*target**2-x*x
                if n % 5 in (2, 3) and gcd(n, mask) == 1:
                    for bits in (4, 6, 8):
                        totals[bits, x % (1 << bits)] += count
            return totals
        expected = bins(reference)
        result = bins(projected)
        assert not parity_diff(result, expected)
        stats["bins"] += len(result.keys() | expected.keys())


def polynomial_check():
    # X is the first full matrix sum after dividing out the scalar.
    polys = [1, 2]
    for _ in range(32):
        polys.append((polys[-1] << 1) ^ polys[-1] ^ polys[-2])
    cases = 0
    for a in range(17):
        for b in range(17):
            value = 0
            for i in range(a+1):
                if (polys[a] >> i) & 1:
                    value ^= polys[b] << i
            for j in range(2*min(a, b)+1):
                value ^= polys[a+b-j]
            assert value == 0
            cases += 1
    print("Local products", cases)


def repeated():
    stats = Counter()
    for m, odd in ((3, 3), (7, 7), (9, 3), (9, 9), (11, 11), (21, 21), (27, 9), (49, 7)):
        common = gcd(m, odd)
        for k in (0, 1, 2):
            for base in (2, 4):
                y = base*odd
                target = (m << k)*y
                if target > 1800:
                    continue
                source = [physical(v) for v in shell(y)]
                if k:
                    rows = (row for row in direct(m, k, -1 if base == 2 else 1))
                else:
                    rows = ((2*t, 2*b, 2*s) for t, b, s in direct_rows(m, 1))
                actual = Counter(pair(row, v) for row in rows for v in source)
                expected = Counter(physical(v)[1] for v in shell(target))
                stats["wrong uncorrected"] += parity_diff(actual, expected)
                for x in actual.keys() | expected.keys():
                    if gcd(x, common) == 1 and (2*target**2-x*x) % 5 in (2, 3):
                        assert (actual[x]-expected[x]) % 2 == 0
                        stats["coprime selected"] += 1
                for j in divisors(common**2):
                    if j > 1:
                        signed_j = j if j % 4 == 1 else -j
                        expected.update(signed_j*physical(v)[1] for v in shell(target//j))
                        stats["corrections"] += 1
                assert not parity_diff(actual, expected)
                stats["cases"] += 1
                stats["coordinates"] += len(actual.keys() | expected.keys())
    print("Repeated", dict(stats))


def unsplit():
    for low, high in ((4, 128), (132, 256)):
        stats = Counter()
        for radius in range(low, high+1, 4):
            lifted = Counter()
            for a, b, c in direct(radius//4, 1, -1):
                x = a+(b+5*c)//2
                u = a+(3*b-5*c)//2
                v = a-(b+c)//2
                assert 2*x*x+u*u+5*v*v == 4*radius**2
                assert (2*x+u+5*v, 2*x+3*u-5*v, 2*x-u-v) == (8*a, 8*b, 8*c)
                lifted[x, abs(u), abs(v)] += 1
            expected = Counter()
            edge = isqrt(2*radius**2)
            for x in range(-edge+(edge+1) % 4, edge+1, 4):
                doubled = 4*radius**2-2*x*x
                for v in range(1, isqrt(doubled//5)+1, 2):
                    u = isqrt(doubled-5*v*v)
                    if u*u+5*v*v == doubled:
                        expected[x, u, v] += 1
            assert lifted == expected
            original = Counter(physical(point)[1] for point in shell(radius))
            changed = Counter(x for x, _, _ in lifted)
            stats["triples"] += len(expected)
            for x in original.keys() | changed.keys():
                n = 2*radius**2-x*x
                stats["coordinates"] += 1
                stats["different counts"] += original[x] != changed[x]
                if n % 5:
                    assert (original[x]-changed[x]) % 2 == 0
                    stats["matching parity"] += 1
        print("Unsplit", low, high, dict(stats))


if __name__ == "__main__":
    for multipliers in ((1, 3, 7, 9), (11, 13, 17, 21)):
        stats = Counter()
        for m in multipliers:
            for level in range(1, 5):
                for sign in (-1, 1):
                    rows = rows_at_level(m, level, sign, stats)
                    for odd in (1, 3, 7):
                        center = (2 if sign == -1 else 4)*odd
                        if gcd(odd, m) == 1 and (m << level)*center <= 768:
                            compare(m, level, center, rows, stats)
                    if sign == -1:
                        stats["wrong boundary sign"] += sum(
                            pair((-a, b, c), (1, 1, 1)) % 4 != 1 for a, b, c in rows)
        print(multipliers, dict(stats))
