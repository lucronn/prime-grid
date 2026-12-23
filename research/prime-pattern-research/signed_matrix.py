"""Small signed matrix certificates, independently checked in finite groups."""

from collections import Counter
from itertools import product
from math import gcd

from cubic_sign_price import ROOM
from cycle_bit import SQUARE_SECONDS
from dyadic import N_BITS


ROWS = tuple(product(range(-2, 3), repeat=2))
LIFTS = tuple(product(range(-1, 2), repeat=2))
BITS = tuple(product(range(2), repeat=2))
MODULI = (7, 55, 175, 343)
SCAN = (((2, -2), (-1, 1)), ((-2, 1), (1, -2)), ((0, 0), (1, -2)))


def determinant(a, b):
    return a[0]*b[1]-a[1]*b[0]


def linear(matrix, vector):
    x, y = vector
    (a, b), (c, d) = matrix
    return a*x+b*y, c*x+d*y


def lift(matrix, target):
    (a, b), (c, d) = matrix
    left, right = (a, c), (b, d)
    det = determinant(left, right)
    if det:
        first, second = determinant(target, right), determinant(left, target)
        if first % det or second % det:
            return None
        return first//det, second//det
    if determinant(left, target) or determinant(right, target):
        return None
    if not any((a, b, c, d)):
        return (0, 0) if target == (0, 0) else None
    # One nonzero row now suffices, with the other forced by compatibility.
    u, v, t = (a, b, target[0]) if a or b else (c, d, target[1])
    g = gcd(u, v)
    if t % g:
        return None
    if v == 0:
        return t//u, 0
    x = (t//g)*pow(u//g, -1, abs(v)//g)
    return x, (t-u*x)//v


def cyclic_test(matrix, totals):
    images = {}
    for n in range(2, 10):
        images[n] = {(u % n, v % n) for u, v in
                     (linear(matrix, w) for w in product(range(n), repeat=2))}
    for target in ROWS:
        possible = all((target[0] % n, target[1] % n) in image for n, image in images.items())
        solution = lift(matrix, target)
        assert possible == (solution is not None)
        if possible:
            assert linear(matrix, solution) == target
        totals["integer criteria"] += 1
        if not possible:
            totals["no lift"] += 1
            totals["no lift, soluble mod 6"] += (target[0] % 6, target[1] % 6) in images[6]


def row_value(pair, row, n):
    return pow(pair[0], row[0], n)*pow(pair[1], row[1], n) % n


def image(matrix, n):
    units = [a for a in range(1, n) if gcd(a, n) == 1]
    first = [(pow(x, matrix[0][0], n), pow(x, matrix[1][0], n)) for x in units]
    second = [(pow(x, matrix[0][1], n), pow(x, matrix[1][1], n)) for x in units]
    return {(a*c % n, b*d % n) for a, b in first for c, d in second}


def check_at(n, r, matrix, shifts, targets, signs, actual, totals):
    v, w = shifts
    c, d = targets
    values = r, r+1
    base = (row_value(values, (v[0], w[0]), n), row_value(values, (v[1], w[1]), n))
    rhs = (row_value(values, (c[0], d[0]), n), row_value(values, (c[1], d[1]), n))
    for s, z in signs.items():
        witness = ((-1)**z[0]*base[0] % n, (-1)**z[1]*base[1] % n)
        expected = ((-1)**s[0]*rhs[0] % n, (-1)**s[1]*rhs[1] % n)
        assert row_value(witness, matrix[0], n) == expected[0]
        assert row_value(witness, matrix[1], n) == expected[1]
        if actual is not None:
            assert expected in actual
            totals["image comparisons"] += 1
        totals["verified"] += 1


def checks():
    totals = Counter()
    arguments = {n: [r for r in range(n) if gcd(r*(r+1), n) == 1] for n in MODULI}
    for i, matrix in enumerate(product(ROWS, repeat=2)):
        cyclic_test(matrix, totals)
        invertible = determinant(*matrix) != 0
        totals["full rank" if invertible else "singular"] += 1
        signs = {}
        for z in BITS:
            u, v = linear(matrix, z)
            signs[u % 2, v % 2] = z
        images = {n: image(matrix, n) for n in (7, 55)}
        for j, (v, w) in enumerate(product(LIFTS, repeat=2)):
            c, d = linear(matrix, v), linear(matrix, w)
            if invertible:
                assert lift(matrix, c) == v and lift(matrix, d) == w
            for n, points in arguments.items():
                selected = points if matrix in SCAN else (points[(i*81+j) % len(points)],)
                for r in selected:
                    check_at(n, r, matrix, (v, w), (c, d), signs, images.get(n), totals)
    print("matrix", dict(totals))
    for n in (7, 55):
        square = [w for w in range(n) if w*w % n == 2]
        roots = [w for w in range(n) if w**3 % n == 1 and gcd(w-1, n) == 1]
        assert bool(square) == bool(roots) == (n == 7)
        print("constant root and nonidentity cube roots", n, square, roots)


def prices():
    # p >= 2^n-1. A nonidentity branch has degree at most 2^(products+quotients).
    # On prescribed quadratic classes each coordinate has at least 2^(n-2) options.
    for bits in (0, 128, 1_000_000):
        lower = N_BITS-2-bits
        print("bits, products for full prime coverage, optimistic days",
              bits, lower, float(lower*SQUARE_SECONDS/86400))
    print("available products per position before overhead", int(ROOM/SQUARE_SECONDS))
    assert N_BITS-2-1_000_000-int(ROOM/SQUARE_SECONDS) > 331_000_000


if __name__ == "__main__":
    checks()
    prices()
