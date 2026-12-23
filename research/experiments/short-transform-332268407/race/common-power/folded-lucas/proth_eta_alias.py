"""Bound disjoint triples with equal sums and matching residue multisets."""

from fractions import Fraction
from math import comb, gcd, prod

from proth_eta import COUNT
from proth_eta_band31 import LIVE
from proth_eta_histogram import MODULI


SCALE = 100_000
SQRT3_UPPER = 173_206


def shortest(a, b, c):
    """Gauss reduction in the plane (x,y,-x-y), using its Euclidean metric."""
    # The third divisibility constraint gives x/a = -(y/b) b/a mod c.
    x, y = a*c, 0
    X, Y = -a*((b*pow(a, -1, c)) % c), b
    while True:
        length = x*x + y*y + (x+y)**2
        other = X*X + Y*Y + (X+Y)**2
        if other < length:
            x, y, X, Y = X, Y, x, y
            length = other
        dot = x*X + y*Y + (x+y)*(X+Y)
        if 2*abs(dot) <= length:
            return x, y, length
        multiple = (2*dot + length) // (2*length)
        X -= multiple*x
        Y -= multiple*y


def score(a, b, c):
    """Upper bound SCALE times J for one assignment of three group products."""
    # If a dominates, (0,bc,-bc) beats every vector with nonzero first entry.
    if a >= 2*b*c or b >= 2*a*c or c >= 2*a*b:
        return 0
    x, y, length = shortest(a, b, c)
    if x == 0 or y == 0 or x+y == 0:
        return 0
    return (SQRT3_UPPER*a*b*c + length - 1) // length


def score_sum():
    """Group the three opposite choices together and name our groups on first use."""
    total = assignments = leaves = 0

    def visit(i, a, b, c, weight):
        nonlocal total, assignments, leaves
        if i == len(MODULI):
            leaves += 1
            assignments += weight
            total += weight*score(a, b, c)
            return
        q = MODULI[i]
        visit(i+1, a, b, c, weight*3)
        visit(i+1, q*a, b, c, weight*(3 if a == 1 else 1))
        if a > 1:
            visit(i+1, a, q*b, c, weight*(2 if b == 1 else 1))
        if b > 1:
            visit(i+1, a, b, q*c, weight)

    visit(0, 1, 1, 1, 1)
    assert assignments == 6**len(MODULI)
    print("Reduced cases, assignments, scaled score sum", leaves, assignments, total)
    return Fraction(total, assignments*SCALE)


def main():
    product = prod(MODULI)
    assert all(gcd(q, product//q) == 1 for q in MODULI)
    assert 3*COUNT < product and COUNT**2 < 4*product
    assert SQRT3_UPPER**2 > 3*SCALE**2
    h, m = Fraction(7, 3), Fraction(7, 6)
    assert 4*COUNT**2 < h*h*3*product and 4 < 3*m*m
    assert h*m < 3
    nonzero = 6*sum((1 + h*h*m//f)**2 for f in (1, 2))
    coefficient = 6*h*m + 12*h*h + h
    assert nonzero == 390 and coefficient == 84
    mean = score_sum()
    assert mean < Fraction(5, 4)
    matrices = nonzero + 2*coefficient*Fraction(5, 4)
    assert matrices == 600
    endpoints = matrices * 6**len(MODULI) * LIVE / 36
    ratio = endpoints / comb(LIVE, 3)
    assert ratio < Fraction(7861, 1_000_000)
    print("One-side score upper bound", mean, float(mean))
    print("Endpoint bound, eligible triples, ratio", endpoints, comb(LIVE, 3), float(ratio))


if __name__ == "__main__":
    main()
