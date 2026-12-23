"""Small common-line matrices, admissible diagonals and finite separation estimates."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from math import gcd, isqrt
from time import process_time

from quadratic_angular_hecke import directions
from quadratic_linear import prime_powers
from quadratic_row_fold import oriented


def accepted(total, spacing):
    if total >= 1024 or (total+1) % 128:
        return False
    last = isqrt((total*total-1)//2)//spacing
    return last >= 1 and all(gcd(total, spacing*t) == 1 for t in range(1, last+1, 2))


def norm_content(norm, odd):
    result = 1
    for p, power in prime_powers(odd):
        part = 1
        while part < power and norm % (part*p)**2 == 0:
            part *= p
        result *= part
    return result


def triangular(entries, matrix):
    """Keep an entry and discard every later column in its row support."""
    selected = []
    forbidden = set()
    neighbors = defaultdict(set)
    for a, b in matrix:
        neighbors[a].add(b)
    for a, b in sorted(entries):
        if b not in forbidden:
            selected.append((a, b))
            forbidden.update(neighbors[a])
    for i, (a, _) in enumerate(selected):
        for j, (_, b) in enumerate(selected):
            if j >= i:
                assert matrix[a, b] == int(i == j)
    return len(selected)


def incidence(spacing, counts):
    ell = spacing//2
    binary = ell & -ell
    odd = ell//binary
    width = binary//4
    rows = list(oriented(1023, width))
    classes = directions(odd)
    contents = {a: norm_content(a, odd) for _, _, a, _ in rows}
    matrix = Counter()
    basis = {}
    endpoints = defaultdict(set)
    for g in classes:
        per_tag = defaultdict(list)
        for x, y, a, tag in rows:
            if (x*g[1]-y*g[0]) % odd:
                continue
            assert gcd(x, y, ell) == contents[a]
            counts["nonunit rows"] += contents[a] != 1
            per_tag[tag].append((x, y, a))
        for tag, candidates in per_tag.items():
            for x, y, a in candidates:
                for u, v, b in per_tag.get((tag+width//2) % width, ()):
                    det = x*v-y*u
                    assert abs(det) % spacing == ell
                    matrix[a, b] += 1
                    counts["oriented incidences"] += 1
                    assert gcd(x, y) <= contents[a]*(abs(det)//ell)
                    if abs(det) != ell:
                        continue
                    assert gcd(a, b, ell) == 1
                    assert (a, b) not in basis
                    basis[a, b] = g, tag % (width//2)
                    if accepted(a+2*b, spacing):
                        for row, point, norm in (((x, y), (u, v), b), ((u, v), (x, y), a)):
                            signed = row[0]*point[1]-row[1]*point[0]
                            endpoints[row, signed, norm % 64].add(point)
    assert all(len(points) <= 4 for points in endpoints.values())
    counts["accepted root groups"] += len(endpoints)
    # Independent entry count without indexing by the dyadic tag.
    direct = Counter()
    for x, y, a, _ in rows:
        for u, v, b, _ in rows:
            if (x*v-y*u) % spacing != ell:
                continue
            ways = sum((x*j-y*i) % odd == (u*j-v*i) % odd == 0 for i, j in classes)
            if ways:
                direct[a, b] += ways
    assert direct == matrix
    unmasked = [edge for edge in basis if matrix[edge] == 1]
    counts["higher-slope collisions"] += len(basis)-len(unmasked)
    catalog = defaultdict(list)
    for a, b in unmasked:
        if not accepted(a+2*b, spacing):
            continue
        flip = contents[a] > contents[b]
        catalog[flip, max(contents[a], contents[b])].append((b, a) if flip else (a, b))
    # The two-variable count is symmetric before weighting by a+2b.
    assert all(matrix[b, a] == value for (a, b), value in matrix.items())
    masks = []
    for (flip, d), edges in catalog.items():
        for a, b in edges:
            assert contents[a] <= d == contents[b]
            assert accepted(b+2*a if flip else a+2*b, spacing)
        masks.append(triangular(edges, matrix))
    counts["unmasked witness"] += triangular(unmasked, matrix)
    counts["accepted witness"] += max(masks, default=0)
    counts["accepted unit entries"] += sum(map(len, catalog.values()))
    counts["populated parent lines"] += len(set(basis.values()))
    return rows, basis, classes, width


def lattice_checks(spacing, rows, basis, classes, width, counts):
    ell = spacing//2
    odd = ell//(ell & -ell)
    # Search all nonzero short vectors, including both even coordinates.
    radius = isqrt(9*ell*ell//1023)
    for g in classes:
        for tag in range(width//2):
            slope = 2+8*tag
            short = any((x or y) and 1023*(x*x+y*y) < 9*ell*ell
                        and (y-slope*x) % (ell//odd) == 0 and (x*g[1]-y*g[0]) % odd == 0
                        for x in range(-radius, radius+1) for y in range(-radius, radius+1))
            if short:
                counts["short lattices"] += 1
            else:
                assert (g, tag) in basis.values()
                counts["basis lattices"] += 1
    assert all(a <= 1023 for x, y, a, tag in rows)


def finite_bounds():
    n = 166_096_422
    low = Q(69314, 100000)
    # For every e>=0, e+1 <= 16*2^(e/25); beyond 50 compare the ratios.
    assert all((e+1)**25 <= 16**25*2**e for e in range(51))
    assert 52**25 < 2*51**25 and 3**25 < 2**41
    divisor_log = Q(n, 25)+32768*4+Q(1256, 1000)*2**26/(25*17*low)
    assert divisor_log < 7_100_000
    # Accepted slope-one Hall-type deletion count, including transposition.
    assert Q(99986, 100000)**3 > Q(1, 4)
    assert 14707+28 < 14900
    group_bits = 1+1_031_727+14900
    rows = 55_365_441-14_707-1-group_bits
    assert 50+2*21_441_300 < 55_365_441-14_707-1
    accepted_log = rows-(7_100_000+86)-(7_100_000+5)
    assert accepted_log > 40_100_000
    # Unmasked basis, content and divisor estimates.
    assert 640*27*320 < 2**26
    assert Q(16, 1)*(Q(7, 2)-1) < 41 and (2**28+1)*2**16 < 7**16
    assert 82/low < 128 and 3*2**28 < 2**30
    assert 2**28*4*(1+n*Q(69315, 100000))**3*40**3 < 2**127
    assert 2*Q(1, 2**129)+2*Q(1, 2**354)+Q(1, 2**150) < Q(1, 2**27)*(Q(1, 320)-Q(1, 512))
    degree = 258+27+1+28+27+8192
    assert degree == 8533
    raw_log = n-27-9-2*degree
    print("Divisor log upper, accepted log lower, unrestricted log lower",
          float(divisor_log), accepted_log, raw_log)


if __name__ == "__main__":
    start = process_time()
    stats = Counter()
    for spacing in (16, 32, 48, 64, 80, 96, 112, 144):
        lattice_checks(spacing, *incidence(spacing, stats), stats)
    print("Small matrices", dict(stats))
    finite_bounds()
    print("Rank control CPU", process_time()-start)

