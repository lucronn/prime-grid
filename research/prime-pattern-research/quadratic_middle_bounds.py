"""Local lifts, extremal coefficients and dyadic coverage of the norm circles."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import comb

from quadratic_collision import conjugate, multiply
from quadratic_gaussian import bilinear
from quadratic_lift import block, gradient, seeds
from quadratic_middle import extensions, residue
from quadratic_reverse import norm
from quadratic_single_bounds import M, N
from root_scale_lattice import exact


ONE = (1, 0, 0, 0)
SQRT_TWO = (0, 1, 0, -1)
IMAGINARY = (0, 0, 1, 0)


def linear_lift(r, h, target, z):
    a, b, _, _ = r
    u, v, _, _ = gradient(r)
    inv = pow(a*v-b*u, -1, h)
    f, s = exact(target-norm(r), 2*h), exact(z-bilinear(r), h)
    t = (v*f-b*s)*inv % (h//2), (a*s-u*f)*inv % h, 0, 0
    return tuple(x+h*y for x, y in zip(r, t))


def local_checks():
    counts = Counter()
    for size in (1, 2, 4):
        g = 8*size
        h, target, zs = block(size)
        z = 800 if size == 2 else zs[0]
        unit = ONE
        actions = set()
        for _ in range(h):
            if residue(unit, g) == ONE and residue(multiply(unit, unit), h) == ONE:
                actions.add(unit)
            unit = residue(multiply(unit, (1, 1, 0, -1)), h)
        assert unit == ONE and len(actions) == min(2, size)
        for r in seeds(g):
            children = set(extensions(r, g, h))
            anchor = min(children)
            calculated = set()
            for a, b in product(range(size), repeat=2):
                direction = multiply(IMAGINARY, (a, b, 0, -b))
                rotation = tuple(x+g*y for x, y in zip(ONE, direction))
                calculated.add(residue(multiply(anchor, rotation), h))
            assert calculated == children
            counts["middle seeds"] += len(children)
            lifts = [linear_lift(child, h, target, z) for child in children]
            for x in lifts:
                assert (norm(x)-target) % (h*h) == (bilinear(x)-z) % (h*h) == 0
                orbit = {residue(multiply(x, unit), h) for unit in actions}
                assert orbit <= children and len(orbit) == len(actions)
                for y in lifts:
                    delta = tuple(b-a for a, b in zip(x, y))
                    third = tuple(2*b-a for a, b in zip(x, y))
                    valid = (norm(third)-target) % (h*h) == (bilinear(third)-z) % (h*h) == 0
                    paired = not any(residue(multiply(SQRT_TWO, delta), h))
                    assert valid == paired == (residue(y, h) in orbit)
                    counts["directed pairs"] += 1
                    counts["valid triples"] += valid
    print("Local checks", dict(counts))


def extreme_jet(top, index):
    """Coefficient of X^(2|top|) after the sign-selecting monomial shift."""
    order = 2*abs(top)
    power = index+abs(top)-int(top < 0)
    if power < 0:
        return comb(order-power-1, order)  # order is even
    return comb(power, order)


def jet_checks():
    checks = 0
    for d in range(1, 9):
        diamond = [(a, b) for a, b in product(range(-d, d+1), repeat=2)
                   if abs(a)+abs(b) <= d]
        for a, b in diamond:
            if abs(a)+abs(b) != d:
                continue
            for c, e in diamond:
                assert extreme_jet(a, c)*extreme_jet(b, e) == int((a, b) == (c, e))
                checks += 1
    print("Extreme jet comparisons", checks)


def chart_checks():
    counts = Counter()
    for level in range(3, 8):
        h = 1 << level
        for k in {2, (level+3)//2}:
            q = 1 << k
            groups = defaultdict(set)
            for point in seeds(h):
                groups[residue(point, q)].add(point)
            for group in groups.values():
                base = min(group)
                image = set()
                for x, y in product(range(h//q), repeat=2):
                    w = multiply(IMAGINARY, (x, y, 0, -y))
                    s = tuple((q//2)*v for v in w)
                    # Geometric series for (1+s)/(1-s), truncated modulo h.
                    rotation = ONE
                    power = s
                    while any(residue(power, h)):
                        rotation = tuple(a+2*b for a, b in zip(rotation, power))
                        power = residue(multiply(power, s), h)
                    image.add(residue(multiply(base, rotation), h))
                assert image == group
                counts["boxes"] += 1
                counts["leaves"] += len(image)
    print("Rotation charts", dict(counts))


def content_and_degree(poly):
    active = [((c & -c).bit_length()-1, i+j) for (i, j), c in poly.items() if c]
    content = min(v for v, _ in active)
    return content, max(degree for v, degree in active if v == content)


def child_polynomial(poly, x, y):
    out = Counter()
    for (a, b), c in poly.items():
        for i, j in product(range(a+1), range(b+1)):
            coefficient = comb(a, i)*comb(b, j)*x**(a-i)*y**(b-j)
            out[i, j] += c*coefficient*2**(i+j)
    return out


def multiplicity_checks():
    monomials = [(i, j) for i, j in product(range(4), repeat=2) if i+j <= 3]
    checks = 0
    for mask in range(1, 1 << len(monomials)):
        poly = {powers: ((mask >> j) & 1)+2*(j-3) for j, powers in enumerate(monomials)}
        v, degree = content_and_degree(poly)
        total = 0
        for x, y in product(range(2), repeat=2):
            child_v, child_degree = content_and_degree(child_polynomial(poly, x, y))
            assert v <= child_v <= v+degree
            total += child_degree
            checks += 1
        assert total <= 2*degree
    print("Content and degree checks", checks)


def tree_checks():
    # Fix one target by symmetry. The most concentrated subset of each
    # size fills the nearest leaves first. Score each shared half-level.
    scores = [4-j.bit_length() for j in range(16)]
    best = defaultdict(int)
    totals = [0]*(1 << 16)
    for mask in range(1, 1 << 16):
        low = mask & -mask
        totals[mask] = totals[mask ^ low]+scores[low.bit_length()-1]
        size = mask.bit_count()
        best[size] = max(best[size], totals[mask])
    for size in range(1, 17):
        assert best[size] == sum(min(size, bound) for bound in (8, 4, 2, 1))
    comparisons = 0
    for level in range(3, 8):
        h = 1 << level
        table = list(seeds(h))
        for k in range(3, level+1):
            populations = Counter(residue(x, 1 << k) for x in table)
            assert set(populations.values()) == {4**(level-k)}
        # Check the valuation used in the tree directly on representative differences.
        for y in table[:8]:
            depths = Counter()
            for x in table:
                delta = tuple(a-b for a, b in zip(x, y))
                a, b, c, d = multiply(delta, conjugate(delta))
                assert c == 0 and d == -b
                absolute = a*a-2*b*b
                if absolute:
                    valuation = (absolute & -absolute).bit_length()-1
                    assert valuation % 2 == 0 and 8 <= valuation < 4*level
                    depths[valuation//2] += 1
                    for k in range(1, level+1):
                        assert (valuation >= 4*k) == (residue(x, 1 << k) == residue(y, 1 << k))
                        comparisons += 1
                else:
                    assert x == y
            assert depths == {j: 2**(2*level-j-1) for j in range(4, 2*level)}
    print("Subsets, valuation comparisons", len(totals)-1, comparisons)


def bounds():
    H = M//2
    G = (H+3)//2
    assert 2*G == H+3 and 3*G == N//2+6
    # Short-kernel exception, using R=2^p and expanding the fourth power.
    k = 100_000
    p = k+100
    expansion = Fraction(4, 3)+Fraction(16, 2**64)
    expansion += Fraction(24*(p+1)+64+22, 2**128)
    assert 8*Fraction(22, 7)**2*expansion < 2**8
    assert 4*p+8-2*G == -54_965_070
    # After erosion the perturbation of Q or D is at most (2 sqrt(X)+e)e.
    assert 3*8*64*2**3 < 2**100
    assert 2*G-2*k-22 == 55_165_456 and 4*G-2*k-21 == 110_530_935
    # log2 N_s > 2n-27. Each exceptional leaf is charged once per root.
    lower = Fraction(2*N-27, 4)
    for log_count, base, wanted in ((2*H-4, 4, 83_048_199),
                                    (2*(H-G), 2*G, 27_682_725)):
        exponent = lower-base-1
        assert exponent == wanted+Fraction(1, 4)
        assert log_count-100 > wanted+3
        assert Fraction(7, 8)**4 > Fraction(1, 2)
        print("Tree bits, regular loss exponent, guaranteed cover bits",
              log_count, float(exponent), wanted)
    for start, wanted in ((2, 41_524_095), (G, 13_841_358)):
        exponent = lower/2-start-Fraction(9, 2)
        assert exponent == wanted+Fraction(5, 8)
        assert H-start-101 > wanted+2
        assert Fraction(3, 4)**8 > Fraction(1, 2**5)
        print("Mixed chart depth, regular loss exponent, guaranteed cover bits",
              H-start, float(exponent), wanted)


if __name__ == "__main__":
    bounds()
    local_checks()
    tree_checks()
    jet_checks()
    chart_checks()
    multiplicity_checks()

