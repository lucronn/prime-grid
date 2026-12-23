"""Small exact checks for odd normal planes of the repeated Euler section."""

from collections import Counter
from itertools import combinations, product
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_rotation_trace import terminal_points


def add(left, scale, right):
    return tuple(x+scale*y for x, y in zip(left, right))


def cross(left, right):
    a, b, c = left
    x, y, z = right
    return b*z-c*y, c*x-a*z, a*y-b*x


def dot(left, right):
    return sum(x*y for x, y in zip(left, right))


def metric(left, right):
    return 4*left[0]*right[0]+left[1]*right[1]+3*left[2]*right[2]


def normal(triple):
    s, b, d = triple
    return 2*s, 2*b, 3*d


def shell(h):
    height = 1 << h
    result = set()
    for s in range(1, height//2, 2):
        for d in range(1, isqrt((height**2-4*s*s)//3)+1, 2):
            square = height**2-4*s*s-3*d*d
            b = isqrt(square)
            if b % 2 and b*b == square:
                result.add((s, b, d))
    assert len(result) == height//4
    return result


def oriented(h):
    rows = [(1, 0, 0)]
    for _ in range(h):
        rows = [(2*b, a+3*d, sign*(a-d)) for a, b, d in rows for sign in (1, -1)]
    planes = {}
    for k, (a, b, d) in enumerate(rows):
        for sign in (1, -1):
            triple = sign*a//2, sign*b, sign*d
            assert triple not in planes
            planes[triple] = k % 2 == 0
    absolute = Counter(tuple(map(abs, triple)) for triple in planes)
    assert absolute == Counter({triple: 8 for triple in shell(h)})
    return planes, absolute


def affine_basis(coefficients, target):
    """A particular solution and a kernel basis for positive primitive coefficients."""
    p, q, r = coefficients
    g = gcd(p, q)
    p, q = p//g, q//g

    def solve(value, z):
        v = (value-r*z)//g
        x = v*pow(p, -1, q) % q
        return x, (v-p*x)//q, z

    point = solve(target, target*pow(r, -1, g) % g)
    first = q, -p, 0
    second = solve(0, g)
    assert dot(coefficients, point) == target
    assert cross(second, first) == coefficients
    return point, first, second


def reduced(first, second):
    while True:
        if metric(second, second) < metric(first, first):
            first, second = second, first
        length = metric(first, first)
        inner = metric(first, second)
        if 2*abs(inner) <= length:
            return first, second
        second = add(second, -((2*inner+length)//(2*length)), first)


def matches(z, m, radius_squared):
    x, y, u = z
    coeff = (2*x, 2*y, 3*u)
    if gcd(*coeff) > 1:
        return set(), 0
    base, v, w = affine_basis(coeff, (1-sum(coeff))//2)
    base = add((1, 1, 1), 2, base)
    v, w = reduced(add(v, 1, v), add(w, 1, w))
    length = metric(v, v)
    a = length*metric(w, w)-metric(v, w)**2
    b = length*metric(base, w)-metric(base, v)*metric(w, v)
    c = length*(metric(base, base)-radius_squared)-metric(base, v)**2
    assert a == 192*m and 4*a >= 3*length**2
    delta = b*b-a*c
    if delta < 0:
        return set(), 0
    lo = -((isqrt(delta)+b)//a)
    hi = (isqrt(delta)-b)//a
    result = set()
    for j in range(lo, hi+1):
        point = add(base, j, w)
        inner = metric(point, v)
        square = inner**2-length*(metric(point, point)-radius_squared)
        root = isqrt(square)
        if root*root != square:
            continue
        for signed in {root, -root}:
            t, rem = divmod(signed-inner, length)
            if not rem:
                result.add(add(point, t, v))
    return result, hi-lo+1


def check_collision(left, right, z):
    diff = add(right, -1, left)
    delta = tuple(x//gcd(*diff) for x in diff)
    direction = cross(left, delta)
    assert cross(direction, z) == delta and gcd(*direction) == 1
    assert 16*dot(direction, direction) >= dot(delta, delta)


def residue_counts(triples, radius_squared, stats):
    for triple in triples:
        coeff = normal(triple)
        _, first, second = affine_basis(coeff, 1)
        # Center the second vector along the first before bounding the cell.
        length = dot(first, first)
        second = add(second, -((2*dot(first, second)+length)//(2*length)), first)
        assert dot(first, first) <= 4*radius_squared
        assert dot(second, second) <= 16*radius_squared
        for p in (5, 7, 11):
            target = 2*pow(radius_squared, -1, p) % p
            count = sum((x*x+4*y*y+3*u*u) % p == target
                        for x, y, u in product(range(p), repeat=3)
                        if (coeff[0]*x+coeff[1]*y+coeff[2]*u) % p == 1)
            assert count == p-(1 if p % 3 == 1 else -1)
            stats["local sections"] += 1


def replay(heights, points):
    stats = Counter()
    for h in heights:
        radius_squared = 4**h
        planes, triples = oriented(h)
        stats["planes"] += len(planes)//2
        stats["triples"] += len(triples)
        residue_counts(triples, radius_squared, stats)
        for m in range(8, 1025, 24):
            if radius_squared**2 >= (m << 19) or m >= 32*radius_squared**2:
                continue
            total = kept = 0
            for z in points.get(m, ()):
                found, lines = matches(z, m, radius_squared)
                assert lines <= 16 and len(found) <= 2*lines
                if 256*m > 9*radius_squared**2:
                    assert len(found) <= 2
                    stats["two cap"] += 1
                assert found == {v for v in planes if dot(normal(v), z) == 1}
                for v, w in combinations(found, 2):
                    check_collision(normal(v), normal(w), z)
                    stats["pairs"] += 1
                total += len(found)
                kept += sum(planes[v] for v in found)
                stats["points"] += 1
                stats["multi"] += len(found) > 1
                stats["max lines"] = max(stats["max lines"], lines)
                stats["max hits"] = max(stats["max hits"], len(found))
            n = radius_squared*m-1
            direct = 0
            for u in range(1, isqrt(n//3)+1, 2):
                rest = n-3*u*u
                twice_y = isqrt(rest)
                direct += twice_y % 4 == 2 and twice_y*twice_y == rest
            assert total == direct
            stats["labels"] += 1
            stats["hits"] += total
            stats["marks"] += total % 2
            stats["branch errors"] += (total-kept) % 2
    print("heights", heights, dict(stats))


def production():
    h, log_x = 55_365_471, 332_192_807
    assert 6*h == log_x+19
    assert 6*h+5 == 332_192_831
    assert 159_305_108-110_730_945 < h
    assert 3*h+8 < 171_000_000
    assert 12**2*8**4 > 2**19
    assert (2*9216-1)*256 <= 9*2**19 < (2*9216+1)*256
    assert 2+4*(8+18*(1+(h+2)*7//10+1)) < 2**32
    assert 2*(2+12*2**32) < 2**37
    assert 275*7_460_379 < 2**31
    print("collision, menu probability exponents",
          3*h+37+23-171_000_000, 31-h)


if __name__ == "__main__":
    production()
    points = terminal_points(1024)
    replay((2, 3, 4, 5, 6), points)
    replay((7,), points)
