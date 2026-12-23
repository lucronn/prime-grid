"""Verify forbidden edges, rectangular probes and clipped mask ranks."""

from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt
from random import Random
from time import process_time

from flint import fmpz

from gfn_theta_raw_mask import FROZEN, MINIMUM, RESERVES, YEAR, multiplication, price


LOW, HIGH = 2468413344, 2911999968
LEFT = [x for x in range(52450, 63551) if gcd(x, 6) == 1]
RIGHT = [y for y in range(41810, 50591) if gcd(y, 6) == 1]


def powers():
    edges = {}
    for t in range(5, isqrt(HIGH)+1, 2):
        if t % 3 == 0:
            continue
        number = t*t
        degree = 2
        while number <= HIGH:
            if number >= LOW:
                ds = [1]
                for p, e in fmpz(number).factor():
                    ds = [d*int(p)**k for d in ds for k in range(e+1)]
                for x in ds:
                    y = number//x
                    if 52450 <= x <= 63550 and 41810 <= y <= 50590:
                        edges[x, y] = max(degree, edges.get((x, y), 0))
            degree += 1
            number *= t
    return edges


def squarefree_part(n):
    for k in range(5, isqrt(n)+1, 2):
        while n % (k*k) == 0:
            n //= k*k
    return n


def by_axes():
    groups = defaultdict(list)
    for y in RIGHT:
        groups[squarefree_part(y)].append(y)
    edges = {(x, y) for x in LEFT for y in groups[squarefree_part(x)] if LOW <= x*y <= HIGH}
    rights = set(RIGHT)
    higher = 0
    for a in range(3, 14):
        base = 5
        while base**a <= HIGH:
            value = base**a
            if value >= LOW and gcd(base, 6) == 1:
                higher += sum(value % x == 0 and value//x in rights for x in LEFT)
            base += 1
    assert not higher
    return edges


def support():
    edges = powers()
    assert set(edges) == by_axes() and set(edges.values()) == {2}
    products = Counter(x*y for x, y in edges)
    assert len(edges) == 78 and len(products) == 70
    assert Counter(products.values()) == {1: 63, 2: 6, 3: 1}
    left = {x: squarefree_part(x) for x, y in edges}
    right = {y: squarefree_part(y) for x, y in edges}
    assert len(left) == len(right) == 43 and len(set(left.values())) == 31
    assert set(left.values()) == set(right.values())
    assert {(x, y) for x in left for y in right
            if left[x] == right[y] and LOW <= x*y <= HIGH} == set(edges)
    for side in (0, 1):
        degrees = Counter(row[side] for row in edges)
        print("Side, forbidden degree histogram", side, sorted(Counter(degrees.values()).items()))
        assert max(degrees.values()) == 6
    print("Forbidden cells, distinct products, active kernel classes",
          len(edges), len(products), len(set(left.values())))
    return left, right, edges


def dot(u, v):
    return (u & v).bit_count() % 2


def support_checks():
    # Cells 0 and 3 are forbidden on a 2 by 2 grid. The two other
    # positions may mark the same product, so the full support matters.
    checks = illegal = 0
    for forbidden in ((0,), (0, 3)):
        valid = [s for s in range(1, 16) if not any(s >> i & 1 for i in forbidden)]
        for b in (2, 3):
            q = 1 << b
            counts = Counter()
            for u, v in product(range(q), repeat=2):
                rows = (u, v)
                choices = [[c for c in range(q) if all(not dot(rows[i//2], c)
                            for i in forbidden if i % 2 == j)] for j in range(2)]
                masks = Counter()
                for columns in product(*choices):
                    mask = sum(dot(rows[i//2], columns[i % 2]) << i for i in range(4))
                    masks[mask] += 1
                    checks += 1
                    illegal += dot(u, columns[1])
                total = sum(masks.values())*q*q
                for mask, m in masks.items():
                    assert all(not (mask >> i & 1) for i in forbidden)
                    for s in valid:
                        if dot(mask, s):
                            counts[s] += F(m, total)
            assert min(counts[s] for s in valid) >= (1-F(2, q))/2
            assert counts[6] > 0 and dot(15, 6) == 0
    assert illegal
    print("Orthogonal choices, nonzero if edge constraint relocated", checks, illegal)


def line_checks():
    # The first two rows share a line. Only the last row shares a line
    # with a column, so the fifth cell must have weight zero.
    points = ((1, 0), (0, 1), (1, 1))
    lines = (points[0], points[0], points[1], points[1], points[2])
    masks = []
    reused = []
    for scalars in product(range(2), repeat=5):
        def weighted(values):
            vertices = [(x*t, y*t) for (x, y), t in zip(lines, values, strict=True)]
            return sum((x*b ^ y*a) << (2*i+j)
                       for i, (x, y) in enumerate(vertices[:3])
                       for j, (a, b) in enumerate(vertices[3:]))
        masks.append(weighted(scalars))
        reused.append(weighted((scalars[0], scalars[0], *scalars[2:])))
    assert all(mask & 16 == 0 for mask in masks)
    supports = [s for s in range(1, 64) if not s & 16]
    hits = [sum(dot(s, m) for m in masks) for s in supports]
    failed = sum(not any(dot(s, m) for m in reused) for s in supports)
    assert min(hits) == 8 and failed > 0
    print("Line checks and failures on scalar reuse", len(masks)*len(supports), failed)


def binary_rank(rows):
    pivots = {}
    for x in rows:
        while x:
            k = x.bit_length()
            if k not in pivots:
                pivots[k] = x
                break
            x ^= pivots[k]
    return len(pivots)


def graph_rank(intervals, n):
    parent = list(range(n+1))

    def find(x):
        while x != parent[x]:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    rank = 0
    for a, b in intervals:
        i, j = find(a), find(b)
        if i != j:
            rank += 1
            parent[i] = j
    return rank


def interval_bits(a, b):
    return (1 << b)-(1 << a)


def clipping():
    intervals = [(bisect_left(RIGHT, (LOW+x-1)//x), bisect_right(RIGHT, HIGH//x)) for x in LEFT]
    assert len(LEFT) == 3700 and len(RIGHT) == 2926
    assert all(0 <= a < b <= len(RIGHT) for a, b in intervals)
    n = sum(b-a for a, b in intervals)
    rounded = sum(1 << (b-a-1).bit_length() for a, b in intervals)
    assert n == 7342047 and (n-1).bit_length() == 23
    ranges = [interval_bits(a, b) for a, b in intervals]
    rank = binary_rank(ranges)
    assert rank == graph_rank(intervals, len(RIGHT)) == 2366
    tests = 0
    for ncols in range(1, 6):
        options = [(a, b) for a in range(ncols+1) for b in range(a, ncols+1)]
        for trial in product(options, repeat=3):
            assert binary_rank(interval_bits(a, b) for a, b in trial) == graph_rank(trial, ncols)
            tests += 1
    print("Clipped count, rounded row capacity, binary rank, graph checks", n, rounded, rank, tests)
    return ranges


def plane(rng, labels, edges, ranges):
    table = multiplication(3)
    lines = [(1, y) for y in range(8)]+[(0, 1)]
    bins = [i for i in range(9) for _ in range(4 if i < 4 else 3)]
    rng.shuffle(bins)
    coloring = dict(zip(sorted(set(labels[0].values())), bins, strict=True))

    def vector(x, classes):
        if x not in classes:
            return rng.randrange(8), rng.randrange(8)
        a, b = lines[coloring[classes[x]]]
        t = rng.randrange(8)
        return table[a][t], table[b][t]

    # On F_2[z]/(z^3+z+1) the field trace is the constant coefficient.
    assert all((a ^ table[a][a] ^ table[table[a][a]][table[a][a]]) == a % 2 for a in range(8))
    rows = [vector(x, labels[0]) for x in LEFT]
    cols = [vector(y, labels[1]) for y in RIGHT]
    masks = {p: sum(((table[p[0]][b] ^ table[p[1]][a]) & 1) << j
                    for j, (a, b) in enumerate(cols)) for p in set(rows)}
    before = [masks[r] for r in rows]
    after = [m & clip for m, clip in zip(before, ranges, strict=True)]
    for x, y in edges:
        assert after[bisect_left(LEFT, x)] >> bisect_left(RIGHT, y) & 1 == 0
    return binary_rank(before), binary_rank(after), sum(m.bit_count() for m in after)


def rates():
    def assess(name, one):
        m = next(j for j in range(1, 50)
                 if price(FROZEN, 1-(1-one)**j)[-1] >= MINIMUM)
        floors = price(FROZEN, 1-(1-one)**m)
        calls = m+23
        print(name, "one, probes, calls, floors and slower days", float(one), m, calls,
              *(round(float(f), 12) for f in floors), float((YEAR-RESERVES[1]-60)/(calls*86400)))
        return m

    assert assess("Unconstrained one-bit control", F(1, 4)) == 6
    assert assess("Degree six b=8", F(3, 8)) == 4
    assert assess("Degree six b=9", F(7, 16)) == 3
    assert assess("Independent nine lines", F(8, 9)*F(7, 16)) == 4
    collision = F(4*4*3+5*3*2, 31*30)
    assert collision == F(78, 930)
    assert assess("Balanced nine lines", (1-collision)*F(7, 16)) == 3


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    support_checks()
    line_checks()
    start = process_time()
    left, right, edges = support()
    clips = clipping()
    rng = Random(20261221)
    for _ in range(3):
        result = plane(rng, (left, right), edges, clips)
        assert result[0] == 6
        print("Before rank, after rank and included cells", *result)
    print("Inventory and three matrices CPU", round(process_time()-start, 6))
    rates()
