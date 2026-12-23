"""Three-dimensional affine lattice inversion for all multipliers in a residue cell."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import isqrt

from quadratic_line_radius_strip_singular_grid_quartet_check import is_prime
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnear import eisenstein
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcheck import checkpoint, direct
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonpatch import odd_root
from root_scale_lattice import reduce_basis


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def add(v, step, t):
    return tuple(a+t*b for a, b in zip(v, step))


def normal(v, w):
    a, b, c = v
    d, e, f = w
    return b*f-c*e, c*d-a*f, a*e-b*d


def form(point):
    length, x, y = point
    return length*length-x*x-3*y*y


def line_parameters(start, step):
    a, c = form(step), form(start)-2
    b = form(add(start, step, 1))-2-a-c
    if not a:
        assert b or c
        return {-c//b} if b and c % b == 0 else set()
    disc = b*b-4*a*c
    if disc < 0 or isqrt(disc)**2 != disc:
        return set()
    root = isqrt(disc)
    return {v//(2*a) for v in (-b+root, -b-root) if v % (2*a) == 0}


def low_y(x, r):
    target = (-1-x*x)*pow(3, -1, 2 << r) % (2 << r)
    y = odd_root(target, 1, r)
    assert y % 4 == 1 and (x*x+3*y*y+1) % (2 << r) == 0
    return y


def accepted(point, p, k):
    length, x, y = point
    return (1 < length < 1 << k and length % 3 == 0 and (length-1) % (2 << p) == 1 << p
            and x > 0 and y % 4 == 1 and form(point) == 2)


def plane_section(x0, y0, r, p, k, center, basis, stats):
    step = 1 << r
    a, b, c = normal(*basis[:2])
    coeff = 3*b*b+c*c
    assert c and coeff != 3*a*a
    constant = a+b*x0+c*y0+step*dot(center, (a, b, c))
    result = set()
    stats["planes"] += 1
    for length in range(1+(1 << p), 1 << k, 2 << p):
        if length % 3:
            continue
        displacement = constant-a*length
        residual = coeff*(length*length-2)-3*displacement**2
        if residual < 0 or isqrt(residual)**2 != residual:
            continue
        for root in {isqrt(residual), -isqrt(residual)}:
            x, rem_x = divmod(3*b*displacement+c*root, coeff)
            y, rem_y = divmod(c*displacement-b*root, coeff)
            if rem_x or rem_y or x % step != x0 or y % step != y0:
                continue
            point = length, x, y
            assert form(point) == 2
            if accepted(point, p, k):
                result.add(point)
    stats["plane points"] += len(result)
    return result


def projection_midpoint(v, norm_squared, bound, x, y, step):
    # Normalized ellipsoid supports, with both radicals rounded down to 1/1024.
    a, b, c = (Fraction(value) for value in v)
    norm_squared = Fraction(norm_squared)
    def unit_support(squared):
        return Fraction(isqrt(1024**2*squared//norm_squared), 1024)

    wide = unit_support(b*b+c*c/3)
    narrow = unit_support(c*c/3)
    offset = (wide-narrow)/2 if b >= 0 else (narrow-wide)/2
    norm_floor = isqrt(1024**2*norm_squared//1)
    return (bound*(15*a/16+offset*Fraction(norm_floor, 1024))
            - (a+b*x+c*y)/step)


def lift(x, r, p, k, stats, allow_plane=False, top_eighth=False):
    if x % 4 != 2:
        return set()
    assert r <= p and p-r < r-1
    y = low_y(x, r)
    shift, residue, step = 1 << (p-r), 1 << (r-1), 1 << r
    rhs = (x*x+3*y*y+1)//(2*step)
    inv = pow(3*y, -1, residue)
    stride, start = shift, 0
    if top_eighth:
        assert p % 2 == 0 and 4*(k-r) <= p
        stride, start = 6*shift, 5*shift
    rows = [(stride, 0, stride*inv % residue), (0, 1, -x*inv % residue), (0, 0, residue)]
    center = (start, 0, (start-rhs)*inv % residue)
    basis, det, _ = reduce_basis(rows, stats, delta=90 if top_eighth else 75)
    assert det[-1] == (residue*stride)**2
    orthogonal = []
    bound = 1 << (k-r)
    for i, row in enumerate(basis):
        v = row
        for u in orthogonal:
            v = add(v, u, -Fraction(dot(v, u), dot(u, u)))
        assert dot(v, v) == Fraction(det[i+1], det[i])
        orthogonal.append(v)
    for i in (2, 1):
        v = orthogonal[i]
        length_squared = dot(v, v)
        if allow_plane and i == 1:
            if length_squared <= 16*bound**2:
                return plane_section(x, y, r, p, k, center, basis, stats)
            a, b, c = normal(*basis[:2])
            if p >= 44 and c and 3*a*a != 3*b*b+c*c:
                extra = plane_section(x, y, r, p, k, center, basis, stats)
                assert extra == exhaustive(x, r, p, k)
                stats["extra planes"] += 1
        if top_eighth:
            assert length_squared > Fraction(8, 5)*bound**2
            midpoint = projection_midpoint(v, length_squared, bound, x, y, step)
        elif length_squared <= 12*bound**2:
            assert not allow_plane and 4*(k-r)+15 > p
            return None
        else:
            midpoint = 0
        amount = round(Fraction(dot(center, v)-midpoint, length_squared))
        center = add(center, basis[i], -amount)
    assert (center[0]-x*center[1]-3*y*center[2]-rhs) % residue == 0
    origin = add((1, x, y), center, step)
    direction = tuple(step*a for a in basis[0])
    result = set()
    for t in line_parameters(origin, direction):
        value = add(origin, direction, t)
        assert form(value) == 2 and value[1] % step == x
        stats["integer roots"] += 1
        if accepted(value, p, k) and (not top_eighth or value[0] >= 7 << (k-3)):
            result.add(value)
    return result


def exhaustive(x, r, p, k):
    step = 1 << r
    bound = 1 << k
    y0 = low_y(x, r)
    result = set()
    for length in range(1+(1 << p), bound, 2 << p):
        if length % 3:
            continue
        for real in range(x, length, step):
            remainder = length*length-2-real*real
            if remainder <= 0:
                continue
            root = isqrt(remainder//3)
            if 3*root*root == remainder:
                for imag in (root, -root):
                    if imag % step == y0:
                        result.add((length, real, imag))
    return result


def supplied(n):
    # The only use of primality in generating occupied test cells.
    assert n % 24 == 7
    root = pow(-3, (n+1)//4, n)
    assert (root*root+3) % n == 0
    prev, x = n, min(root, n-root)
    while x*x > n:
        prev, x = x, prev % x
    y = isqrt((n-x*x)//3)
    assert x*x+3*y*y == n
    return x, y if y % 4 == 1 else -y


def address_checks(exponents):
    stats = Counter()
    for p in exponents:
        k = p+6
        for b in range(1, 64, 2):
            length = 1+(b << p)
            if length % 3:
                continue
            n = length*length-2
            stats["labels"] += 1
            if p < 39:
                prime = is_prime(n)
            else:
                high, low = checkpoint(b, p+1, n, False)
                prime = (high+low) % n == 0
                assert prime == (direct((n+1)//4, n) == 0)
            if not prime:
                continue
            x, y = supplied(n)
            stats["prime seeds"] += 1
            stats["negative y"] += y < 0
            for r in sorted({min(k-(p-15)//4, p), p}):
                step = 1 << r
                for low in {2, step-2, x % step, (x-4) % step, (x+4) % step}:
                    points = lift(low, r, p, k, stats)
                    if points is None:
                        stats["unresolved"] += 1
                        continue
                    assert len(points) <= 2 and points == exhaustive(low, r, p, k)
                    assert ((length, x, y) in points) == (x % step == low)
                    stats["queries"] += 1
                    stats["occupied"] += bool(points)
                assert lift(1, r, p, k, stats) == set()
    assert stats["prime seeds"] and stats["negative y"]
    print("Supplied cells", dict(stats))


def plane_checks():
    stats = Counter()
    for p in (*range(30, 34), *range(44, 54)):
        k = p+6
        r = (2*k+18)//3
        assert 2*k+16 <= 3*r and r <= p
        addresses = set(range(2, 256, 4)) if p <= 33 else set()
        if p >= 44:
            for b in range(1, 64, 2):
                length = 1+(b << p)
                n = length*length-2
                if length % 3 == 0 and sum(checkpoint(b, p+1, n, False)) % n == 0:
                    x, _ = supplied(n)
                    addresses.add(x % (1 << r))
        for x in sorted(addresses):
            points = lift(x, r, p, k, stats, allow_plane=True)
            assert points == exhaustive(x, r, p, k)
            stats["cells"] += 1
            stats["points"] += len(points)
    print("Lower precision", dict(stats))


def projection_checks():
    stats = Counter()
    for p in range(36, 60, 2):
        k = p+8
        r = k-p//4
        step = 1 << r
        addresses = {2, step-2}
        for b in range(224, 256):
            length = 1+(b << p)
            if b % 6 != 5:
                continue
            n = length*length-2
            stats["labels"] += 1
            prime = sum(checkpoint(b, p+1, n, False)) % n == 0
            assert prime == (direct((n+1)//4, n) == 0)
            if prime:
                stats["prime seeds"] += 1
                x, _ = supplied(n)
                addresses.update((x+offset) % step for offset in (-4, 0, 4))
        for x in sorted(addresses):
            actual = lift(x, r, p, k, stats, top_eighth=True)
            expected = {point for point in exhaustive(x, r, p, k)
                        if point[0] >= 7 << (k-3)}
            assert actual == expected and len(actual) <= 2
            stats["cells"] += 1
            stats["occupied"] += bool(actual)
    assert stats["occupied"] and stats["cells"] > stats["occupied"]
    print("Full top eighth", dict(stats))


def short_control():
    low, p, k = 3, 4, 11
    bins = defaultdict(set)
    for length in range(1+(1 << p), 1 << k, 2 << p):
        if length % 3:
            continue
        for x, y in eisenstein(length*length-2):
            bins[abs(x) % (1 << low)].add((length, abs(x), y if y % 4 == 1 else -y))
    assert max(map(len, bins.values())) > 2
    checks = 0
    for x, points in bins.items():
        assert points == exhaustive(x, low, p, k)
        y = low_y(x, low)
        step, mod = 1 << (p-low), 1 << (low-1)
        vectors = [a for a in product(range(-3, 4), repeat=3)
                   if a[0] % step == 0 and (a[0]-x*a[1]-3*y*a[2]) % mod == 0]
        for left, right in combinations(vectors, 2):
            cross = normal(left, right)
            if not any(cross):
                continue
            assert all(j % step == 0 for j in cross)
            a, b, c = (j//step for j in cross)
            assert (3*a*a+3*b*b+c*c) % (mod//step) == 0
            checks += 1
    print("Short cells", sorted((x, len(values)) for x, values in bins.items()),
          "nonzero crosses", checks)


if __name__ == "__main__":
    address_checks(range(24, 34))
    address_checks(range(44, 54))
    short_control()
    plane_checks()
    projection_checks()
