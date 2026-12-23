"""Dual bounds for nonnegative mixed moments of eight terminal occupancy counts."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import comb, factorial, prod

from quadratic_line_radius_strip_singular_grid_cmbulk import local_roots
from quadratic_line_radius_strip_singular_grid_cmcapacity import shapes
from quadratic_line_radius_strip_singular_grid_cmwheel import merge

GAP = 7
LIMIT = 1024
ORDER = 20
ROOTS = local_roots(GAP, LIMIT)
CORE = tuple(i for i in range(1444) if i % 5 in (0, 1, 4))
QUOTAS = (21, 13, 13, 13, 8, 8, 8, 5)
DENSITY = prod(F(p-2, p) for p, _ in ROOTS)


def rank(row):
    """Largest Fibonacci tree certified by this embedding, allowing unary paths."""
    if len(row) < 2:
        return len(row)
    lo, hi = sorted(rank([x//2 for x in row if x % 2 == r]) for r in (0, 1))
    return max(hi, min(hi+1, lo+2)) if lo else hi


def embedding():
    admitted = [x for x in CORE if all(x % p not in (0, u) for p, u in ROOTS if p <= 178)]
    ranks = [rank([x//8 for x in admitted if x % 8 == r]) for r in range(8)]
    assert min(ranks) >= 7
    sizes = [0, 1, 2]
    weights = [0, 1, 2]
    for _ in range(8):
        sizes.append(sizes[-2]+sizes[-1])
        weights.append(merge(weights[-2], weights[-1]))
    assert sizes[7] == 21 and sizes[10] == 89
    assert weights[8]+weights[9] == 257 and weights[10] == 342
    assert sorted((sizes[4],)+(sizes[5],)*3+(sizes[6],)*3+(sizes[7],)) == sorted(QUOTAS)
    print("Core, clean, ranks, Fibonacci weights", len(CORE), len(admitted), ranks, weights)


def joint(points, roots):
    return prod(F(p-len({(x+j) % p for x in points for j in (0, u)}), p)
                for p, u in roots)


def controls():
    roots = ROOTS[:3]
    cells = ((0, 2, 6, 8), (1, 3, 5, 9))
    hist = Counter()
    for shifts in product(*(range(p) for p, _ in roots)):
        hist[tuple(sum(all((x-shift) % p not in (0, u)
                           for (p, u), shift in zip(roots, shifts)) for x in cell)
                   for cell in cells)] += 1
    for a, b in product(range(5), repeat=2):
        direct = sum(comb(x, a)*comb(y, b)*n for (x, y), n in hist.items())
        expansion = sum(joint(left+right, roots) for left in combinations(cells[0], a)
                        for right in combinations(cells[1], b))
        assert F(direct, sum(hist.values())) == expansion
    print("Toy translations and mixed moments", sum(hist.values()), 25)


@cache
def pair(distance):
    return joint((0, distance), ROOTS)


def prefix():
    cells = set()
    for lag in (20, 21, 22):
        for slots in shapes(lag, lag-GAP):
            assert any(set(x+t for x in CORE) <= set(slots) for t in range(5))
            for r in range(8):
                row = tuple(x for x in slots if x % 8 == r)
                cells.add(tuple(x-row[0] for x in row))
    means = []
    variances = []
    for row in cells:
        mean = len(row)*DENSITY
        counts = Counter(y-x for x, y in combinations(row, 2))
        second = mean+2*sum(n*pair(d) for d, n in counts.items())
        means.append(mean)
        variances.append(second-mean**2)
    print("Normalized cells, minimum mean, maximum variance",
          len(cells), float(min(means)), float(max(variances)))
    assert min(means) > 32 and max(variances) < F(62, 5)


def tail():
    log_error = 12*F(2072, 1000)/(8192*26*F(69, 100))+F(2, 2**26-2)
    lower = F(265801708855961769, 2**61)*F(26, 40)*(1-log_error)
    assert lower > F(749, 10000) > DENSITY/4
    reciprocal = 2*(F(1, LIMIT**2)+F(1, 8*LIMIT))
    penalty = 2*ORDER*(ORDER-1)*reciprocal/(1-F(2*ORDER, LIMIT))
    assert penalty < F(1, 5)
    print("TF40 lower, tail retention, joint correction",
          float(lower), float(lower/DENSITY), float(1-penalty))


def penalty(r):
    if r == 1:
        return F(61, 10)
    if r == 2:
        return F(5, 2)
    return F(13, 10)


@cache
def debit(r):
    v = F(4, 5)*F(33-r, 32)
    assert r*(v+penalty(r)*v**2) >= 1+F(ORDER-r, 4)/F(13, 10)
    return penalty(r)*F(62, 5)*sum(F(1, (32-j)**2) for j in range(r))


def partitions(n, largest=ORDER, cells=8):
    if not n:
        yield ()
    elif cells:
        for r in range(min(n, largest), 0, -1):
            for rest in partitions(n-r, r, cells-1):
                yield (r,)+rest


def ratio(parts):
    correction = 1-sum(map(debit, parts))
    assert correction > 0
    gap = parts[0]-(parts+(0,))[1]
    orientation = (1+7*F(13, 21)**gap)/8
    counts = prod(F(comb(32, r), comb(b, r)) for r, b in zip(parts, QUOTAS))
    return F(4, 5)*F(1, 4)**sum(parts)*counts*correction/orientation


def certificate():
    assert sum(F(204, 125)**j/factorial(j) for j in range(10)) > 5
    rows = [(ratio(parts), parts) for n in range(1, ORDER+1) for parts in partitions(n)]
    lower, worst = min(rows)
    assert 0 < lower < 1
    # Upper-bound each base success floor with log 2 > .69 and log 10 < 2.31.
    for n in (28471879, 14235939, 7117969):
        linear = F(95, 100)*F(36999, 10000)*n/(332192847*F(69, 100))
        quadratic = F(105, 100)*(F(37003, 10000)*n/(99999999*F(231, 100)))**2
        assert linear-quadratic < F(22, 100)
    counts = [32768, 16384, 8192, 8192]
    volume = sum(n*F(78, 100)**i for i, n in enumerate(counts, 2))
    charge = counts[0]*F(78, 100)**2*lower
    print("Partitions, minimizer, per-bin lower, third-group lower",
          len(rows), worst, float(lower), float(charge))
    assert charge > F(603277659, 10**11)
    density45 = F(665848, 10**7)
    assert 4*density45 < DENSITY
    lower45 = lower*(4*density45/DENSITY)**ORDER
    print("TF45 per-bin and four-group lower", float(lower45), float(volume*lower45))
    assert volume*lower45 > F(603277659, 10**11)


if __name__ == "__main__":
    controls()
    embedding()
    prefix()
    tail()
    certificate()
