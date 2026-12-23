"""Frobenius sign controls on Boolean sets and reciprocal Laurent equations."""

from collections import Counter
from itertools import product
from math import gcd

from character import jacobi
from cycle_check import cycles
from overlap_check import transpositions


def sign_on(points, image):
    index = {point: i for i, point in enumerate(points)}
    permutation = [index[image(point)] for point in points]
    return (-1)**len(transpositions(permutation))


def smith():
    total = proper = 0
    for n in (*range(3, 26, 2), 35):
        if n % 3 == 0:
            continue
        points = set(product(range(n), repeat=2))

        def image(point):
            x, y = point
            return 3*x % n, 3*y % n

        matrices = product((-1, 0, 1), repeat=4)
        if n == 35:
            matrices = [(5, 0, 0, 1), (5, 0, 0, 7)]
        for a, b, c, d in matrices:
            common = gcd(a, b, c, d)
            second = abs(a*d-b*c)//common if common else 0
            u, v = gcd(n, common), gcd(n, second)
            proper += any(1 < k < n for k in (u, v))
            roots = {(x, y) for x, y in points if (a*x+b*y) % n == (c*x+d*y) % n == 0}
            predicted = jacobi(3, u)*jacobi(3, v)
            assert len(roots) == u*v
            assert sign_on(roots, image) == predicted
            assert sign_on(points-roots, image) == predicted  # Full square has sign +1.
            total += 1
    print("Smith systems, proper divisors", total, proper)


def trim(f):
    while f and f[-1] == 0:
        f.pop()
    return f


def remainder(f, g):
    """Little-endian coefficient lists over F_3."""
    out = trim(f.copy())
    while len(out) >= len(g):
        offset = len(out)-len(g)
        scale = out[-1]*g[-1] % 3
        for j, value in enumerate(g):
            out[offset+j] = (out[offset+j]-scale*value) % 3
        trim(out)
    return out


def common_roots(f, g):
    while g:
        f, g = g, remainder(f, g)
    return [v*f[-1] % 3 for v in f]


def factor_degrees(f):
    """For squarefree f, count roots fixed by each Frobenius power."""
    degree = len(f)-1
    residues = [0, 1]
    counts = {}
    for d in range(1, degree+1):
        next_power = [0]*(3*len(residues))
        next_power[::3] = residues
        residues = remainder(next_power, f)
        difference = residues+[0]*max(0, 2-len(residues))
        difference[1] = (difference[1]-1) % 3
        roots = len(common_roots(f, trim(difference)))-1
        roots -= sum(j*num for j, num in counts.items() if d % j == 0)
        assert roots >= 0 and roots % d == 0
        if roots:
            counts[d] = roots//d
    assert sum(j*num for j, num in counts.items()) == degree
    return counts


def expanded_sign(n, f, reciprocal=True):
    if reciprocal:
        union = [0]*(2*len(f)-1)
        for i, a in enumerate(f):
            for j, b in enumerate(reversed(f)):
                union[i+j] = (union[i+j]+a*b) % 3
        f = trim(union)
    roots = common_roots([2]+[0]*(n-1)+[1], f)
    degrees = factor_degrees(roots)
    return (-1)**(len(roots)-1-sum(degrees.values())), degrees


def equalities_only(f, order):
    sums = Counter()
    for i, value in enumerate(f):
        sums[i % order] += value
    return all(v % 3 == 0 for v in sums.values())


def reciprocal_equations():
    short = [trim(list(c)) for c in product((0, 1, 2), repeat=4)
             if next((v for v in c if v), 0) == 1]
    extra = [1, 2]+[0]*25+[2]
    total = negative = 0
    for n in (5, 7, 13, 35, 65, 91, 1001):
        even_cycles = Counter(n//gcd(n, orbit[0]) for orbit in cycles(n, 3)
                              if len(orbit) % 2 == 0)
        for f in short+[extra]:
            predicted = sum(count for d, count in even_cycles.items() if equalities_only(f, d))
            sign, _ = expanded_sign(n, f)
            assert sign == (-1)**predicted
            total += 1
            negative += sign < 0
    print("reciprocal tests, negative signs", total, negative)
    assert expanded_sign(1001, extra, False) == (-1, {6: 1})
    assert expanded_sign(1001, extra) == (1, {6: 2})
    assert expanded_sign(91, extra, False) == (-1, {6: 1})
    assert all(expanded_sign(d, extra, False) == (1, {}) for d in (7, 13))
    # Positive control for the sign and a five-term limit to the reduction.
    assert expanded_sign(35, [2, 0, 0, 0, 0, 1]) == (-1, {1: 1, 4: 1})
    assert expanded_sign(35, [1]*5) == (-1, {4: 1})
    assert jacobi(3, 35) == 1 and not equalities_only([1]*5, 5)
    print("N=1001, single order-91 orbit and reciprocal union", {6: 1}, {6: 2})


def ordinary_sign_pairs():
    for n, g, period in ((2465, 3, 112), (2465, 13, 28), (257, 3, 256), (65, 3, 12)):
        lengths = [len(orbit) for orbit in cycles(n, g)]
        assert jacobi(g, n) == (-1)**len(lengths) == -1
        assert lengths[0] == period
        assert any(j % 8 == 0 for j in lengths) == (period % 8 == 0)
        print("N, multiplier, order, s=3 determinant", n, g, period, int(period % 8 != 0))


if __name__ == "__main__":
    smith()
    reciprocal_equations()
    ordinary_sign_pairs()
