"""Tiny integral projections, determinant classes and complete-slope exchanges."""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import gcd, isqrt

from flint import fmpz_mat

from quadratic_line_cartier import ideal_points
from quadratic_line_interchange import NORMALS, SLOPE, dot, minus, reflect
from quadratic_line_radius import H, K_BITS
from quadratic_theta_block import theta


def outgoing(normal):
    denominator = dot(normal, normal)
    factor = 2*dot(normal, SLOPE)
    row = tuple(denominator*a-factor*b for a, b in zip(SLOPE, normal))
    assert dot(row, row) == 2*denominator**2
    return row, denominator


def plane(point, t, s, row, denominator):
    normal = tuple(t*a-s*denominator*b for a, b in zip(row, SLOPE))
    assert dot(point, normal) == 0
    if not any(normal):
        assert abs(t) == abs(s) and row == tuple((s//t)*denominator*b for b in SLOPE)
    return any(normal)


def projections(label, positive, stats):
    """At this seed eliminate either variable from (x-a)(y-b) = 0."""
    a, y1 = positive[0]
    x2, b = positive[-1]
    signed = {(i*x, j*y) for x, y in positive for i, j in product((-1, 1), repeat=2)}
    truth = {(x, y) for x, y in signed if (x-a)*(y-b) == 0}
    xs, ys = {a, x2, -x2}, {b, y1, -y1}
    assert {x for x, _ in truth} == xs and {y for _, y in truth} == ys
    recovered = set()
    for x, y in product(xs, ys):
        assert (x-a)**2*(x*x+8*b*b-label) == 0
        assert (y-b)**2*(a*a+8*y*y-label) == 0
        if x*x+8*y*y == label and (x-a)*(y-b) == 0:
            recovered.add((x, y))
        stats["root pairs"] += 1
    assert truth == recovered
    assert ((a, b) in truth) == (a*a+8*b*b == label) == (len(positive) == 1)
    stats["mismatched linear roots"] += (a, b) not in truth
    stats["compatible linear roots"] += (a, b) in truth


def planted(pairs, a, z, stats):
    (t, first), (s, second) = pairs[:2]
    normal = minus(first, second)
    row, denominator = outgoing(normal)
    for i, j, start, end in ((t, s, first, second), (s, t, second, first)):
        assert reflect(start, normal) == end
        assert plane(start, i, j, row, denominator)
        # A translation chosen from the two points gives a partial rational return.
        x, y = start[0], (start[1]+start[2])//4
        h, k = end[0]-x, (end[1]+end[2])//4-y
        source, target = a*a-2*(z*i)**2, a*a-2*(z*j)**2
        constant = h*h+8*k*k+source-target
        assert 2*h*x+16*k*y+constant == 0
        assert (2*h*x+constant)**2 == 32*k*k*(source-x*x)
        assert (16*k*y+constant)**2 == 4*h*h*(source-8*y*y)
        assert a*a*(j*j-i*i) != 0  # j² times source on the target zero fiber
        stats["planted returns"] += 1


def split_factors(c, u, left, right, stats):
    assert left*right == c*u*u and min(left, right) > 0
    c1 = gcd(left, c)
    c2 = c//c1
    assert right % c2 == 0
    f, g = left//c1, right//c2
    w = gcd(f, g)
    r, h = isqrt(f//w), isqrt(g//w)
    assert (c1*w*r*r, c2*w*h*h) == (left, right)
    assert gcd(r, h) == 1 and w*r*h == u
    triple = (w, r, h)
    biggest = max(triple)
    stats["tied maxima"] += triple.count(biggest) > 1
    assert (u//biggest)**3 <= u*u
    stats["degree 2" if biggest == w else "degree 4"] += 1


def factor_controls():
    stats = Counter()
    for c, u in product(range(1, 33), range(1, 32, 2)):
        value = c*u*u
        for divisor in range(1, isqrt(value)+1):
            if value % divisor:
                continue
            for left in {divisor, value//divisor}:
                split_factors(c, u, left, value//left, stats)
                stats["splits"] += 1
    assert min(stats["tied maxima"], stats["degree 2"], stats["degree 4"]) > 0
    print("Factor controls", dict(stats))


def transverse(occupied, radius, base, u, stats):
    # Sign changes of the point are absorbed by the signs of the coefficients.
    for norm in (1, 8, 9, 17):
        buckets = defaultdict(list)
        directions = [(a, b) for a in range(5) for b in range(-1, 2)
                      if a*a+8*b*b == norm and (a or b > 0)]
        for (t, x, y), (a, b) in product(occupied, directions):
            coordinate = abs(a*x+8*b*y)
            buckets[coordinate].append((t, abs(a*y-b*x)))
            stats["transverse inputs"] += 1
        for coordinate, entries in buckets.items():
            for (t, v), (s, other) in combinations(sorted(entries), 2):
                if s == t:
                    continue
                c = norm*base*base*(s*s-t*t)
                left, right = 2*(v-other), 2*(v+other)
                split_factors(c, u, left, right, stats)
                assert 2*coordinate**2 == (2*norm*(radius**2-2*(base*u*t)**2)
                                            -(left+right)**2)
                stats[f"collisions at {norm}"] += 1


def miniature():
    stats = Counter()
    directions = [outgoing(v) for v in NORMALS]
    for k, wheel, u in product(range(4, 10), (1, 7), range(1, 12, 2)):
        a = 2*4**k-1
        z = (1 << k)*wheel*u
        limit = isqrt((a*a-1)//(2*z*z))
        if limit == 0:
            continue
        occupied = []
        transverse_points = []
        for t in range(1, limit+1, 2):
            label = a*a-2*(z*t)**2
            points = ideal_points(label)
            if k <= 6:
                assert set(theta(label)) == points
                stats["direct labels"] += 1
            stats["labels"] += 1
            positive = sorted((x, y) for x, y in points if y % 2)
            if not positive:
                continue
            projections(label, positive, stats)
            transverse_points.extend((t, x, y) for x, y in positive)
            x, y = positive[0]
            occupied.append((t, (x, 2*y+z*t, 2*y-z*t)))
            for (x, y), i, j, sign in product(positive, (-1, 1), (-1, 1), (-1, 1)):
                point = (i*x, 2*j*y+sign*z*t, 2*j*y-sign*z*t)
                assert dot(point, point) == a*a and dot(SLOPE, point) == 2*z*sign*t
                stats["signed points"] += 1
                for row, denominator in directions:
                    s, rem = divmod(dot(point, row), denominator*2*z)
                    stats["direction tests"] += 1
                    if rem == 0 and s % 2 and abs(s) <= limit:
                        if plane(point, sign*t, s, row, denominator):
                            stats["off-axis levels"] += 1
                        else:
                            stats["axis levels"] += 1
        if len(occupied) >= 2:
            planted(occupied, a, z, stats)
        transverse(transverse_points, a, z//u, u, stats)
        stats["batches"] += 1
    assert stats["batches"] == 65 and stats["labels"] == 1528
    assert all(stats[k] for k in ("planted returns", "mismatched linear roots",
                                  "compatible linear roots"))
    print("Complete slopes", dict(stats))


def determinant(points, d):
    rows = [[z**b*j**i for b in (0, 1) for i in range(d+1)] for j, z in points]
    return int(fmpz_mat(rows).det())


def curves():
    stats = Counter()
    for p in (3, 5, 7, 11):
        for r, w, a in product(range(p), (-1, 0, 1), (0, 3)):
            if (2*r+w) % p == 0:
                continue
            points = [(z*z+w*z+a, z) for z in range(r, r+10*p, p)]
            rows = [[1, j, z, j*j, j*z, z*z] for j, z in points[:5]]
            minors = [(-1)**i*int(fmpz_mat([row[:i]+row[i+1:] for row in rows]).det())
                      for i in range(6)]
            assert gcd(*minors) == abs(minors[1]) > 0
            assert minors == [minors[1]*c for c in (-a, 1, -w, 0, 0, -1)]
            stats["primitive interpolations"] += 1
            for d in range(1, 5):
                length = 2*d+2
                value = determinant(points[:length], d)
                assert value and value % p**(length*(length-1)//2) == 0
                stats["smooth determinants"] += 1
        # On z²-2j²=p² all four points are in a singular class modulo p.
        singular = [(p*j, p*z) for j, z in ((0, 1), (0, -1), (2, 3), (2, -3))]
        assert all(z*z-2*j*j == p*p for j, z in singular)
        value = abs(determinant(singular, 1))
        assert value == 48*p**4 and value % p**6
        stats["singular failures"] += 1
    print("Integral curves", dict(stats))


def exponents():
    bits = K_BITS-H-2*13-10
    radius_bits = 2*K_BITS+1
    central = 3+(7*radius_bits+77)//78
    family = 28+10
    assert central == 14_906_092 and 3*bits > radius_bits
    direction = bits-central-family
    assert direction == 67_386_592
    degree = 2**20
    m = 2*(4*degree+2)
    assert m < 2**24
    terms = (m+1)*(m+2)//2
    assert terms < 2**48 and 8*m*terms+1 < 2**76
    prime_bits = bits//2+100
    assert bits % 2 == 0 and prime_bits-1-(prime_bits+1).bit_length() > 76
    # Divide both logs by d+1. Bound log2((2d+2)!)/(d+1) by 42.
    d = 2**20-1
    margin = prime_bits*(2*d+1)-bits*(d+3)-42
    assert margin > 0
    exceptional = 1+2*24+76+20+prime_bits+1+1
    rational = bits-exceptional-family
    assert rational > 41_146_000
    print("Direction, determinant margin, exceptional bits, rational",
          direction, margin, exceptional, rational)
    # u < 2^(k-h-r+1/2) times (1+2^(-r-8.5)).
    upper = K_BITS-H-13+1
    assert upper == 82_292_746
    assert 7*upper > 3*(radius_bits+50_000)
    transverse_margin = 256*(2*d+1)-13*upper//2-42
    assert transverse_margin > 0
    divisor_bits = 100_000+28+2*41_003+28
    forms_bits = 4*50_002
    total = forms_bits+divisor_bits+2+286+28+family+(5*upper+5)//6
    assert bits-total == 13_333_009
    print("Transverse margin, divisor bits, forms bits, exponent",
          transverse_margin, divisor_bits, forms_bits, bits-total)


if __name__ == "__main__":
    exponents()
    curves()
    factor_controls()
    miniature()
