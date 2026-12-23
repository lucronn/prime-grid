"""Integral circle bounds and explicit involution boundaries on wrapped draws."""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpz

from quadratic_line_cubes import INDEX_BITS, W
from quadratic_line_fourth import even_lines
from quadratic_line_start import K_BITS


AXES = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
NORMALS = ((1, 1, 1), (2, -1, 3), (1, 2, 0))
SLOPE = (0, 1, -1)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def cross(x, y):
    a, b, c = x
    d, e, f = y
    return b*f-c*e, c*d-a*f, a*e-b*d


def minus(x, y):
    return tuple(a-b for a, b in zip(x, y))


def reflect(x, v):
    """An ambient reflection may have a nonintegral image."""
    numerator = 2*dot(x, v)
    den = dot(v, v)
    if any(numerator*a % den for a in v):
        return None
    return tuple(b-a*numerator//den for a, b in zip(v, x))


def divisors(n):
    return prod(int(e)+1 for _, e in fmpz(n).factor())


def section(a, points, stats):
    x, y, z = points[:3]
    w = minus(y, x)
    v = cross(w, minus(z, x))
    d = dot(v, v)
    assert 0 < d <= 16*a**4 and dot(w, w) <= 4*a*a
    h = dot(v, x)
    value = dot(w, w)*(d*a*a-h*h)
    assert 0 < value <= 64*a**8
    image = {(dot(cross(v, w), u), dot(w, u)) for u in points}
    assert len(points) == len(image) <= 6*divisors(value)
    assert all(s*s+d*t*t == value for s, t in image)
    stats["circle sections"] += 1
    stats["circle points"] += len(points)


def central(a, v, points, stats):
    w = points[0]
    d = dot(v, v)
    delta = prod(int(p) for p, e in fmpz(d).factor() if e % 2)
    scale = delta*isqrt(d//delta)
    image = set()
    for x in points:
        u = dot(cross(v, w), x)
        assert u % scale == 0
        image.add((dot(w, x), u//scale))
    assert len(points) == len(image) <= 6*divisors(a**4)
    assert all(s*s+delta*t*t == a**4 for s, t in image)
    stats["central sections"] += 1
    stats["central points"] += len(points)


def circle_controls():
    stats = Counter()
    for a in range(1, 33):
        sphere = set()
        for x in range(-a, a+1):
            bound = isqrt(a*a-x*x)
            for y in range(-bound, bound+1):
                z = isqrt(a*a-x*x-y*y)
                if x*x+y*y+z*z == a*a:
                    sphere.update(((x, y, z), (x, y, -z)))
        for v in AXES+NORMALS:
            groups = defaultdict(list)
            for x in sphere:
                groups[dot(v, x)].append(x)
            for h, points in groups.items():
                if len(points) >= 3:
                    section(a, points, stats)
                if h == 0:
                    central(a, v, points, stats)
    print("Small Euclidean spheres", dict(stats))


def pair_controls():
    stats = Counter()
    for period in (2, 4, 8, 16):
        for size in range(1, period+1):
            counts = Counter()
            for start, step in product(range(period), range(1, period, 2)):
                indices = sorted((start+j*step) % period for j in range(size))
                counts.update(combinations(indices, 2))
                stats["draws"] += 1
            for i, j in combinations(range(period), 2):
                h = (j-i) & (i-j)
                gap = min(size % (2*h), -size % (2*h))
                assert 2*counts[i, j] == size*size-gap*gap
                stats["pair laws"] += 1
    # On a fixed step the adjacent pair has probability 1/16 > (2/16)^2.
    assert sum({0, 1} <= {i, (i+1) % 16} for i in range(16)) == 1
    print("Uniform odd-affine checks", dict(stats))


def positive_points(a, d, stats):
    n = a*a-2*d*d
    assert n > 0 and d > 0 and d % 2 == 0
    for y in range(1, isqrt((n-1)//8)+1, 2):
        stats["coordinate probes"] += 1
        x = isqrt(n-8*y*y)
        if x*x+8*y*y == n:
            assert x % 2 == 1
            yield x, y


def signed_images(d, positive):
    for x, y in positive:
        for s, t, u in product((-1, 1), repeat=3):
            yield s*x, 2*t*y+u*d, 2*t*y-u*d


def same_label(a, d, positive, stats):
    n = a*a-2*d*d
    values = [(s*x, t*y) for x, y in positive for s, t in product((-1, 1), repeat=2)]
    for (x, y), (z, w) in product(values, repeat=2):
        real, imag = z*x+8*y*w, 2*(x*w-y*z)
        assert real*real+2*imag*imag == n*n
        denominator = n//gcd(n, real, imag)
        assert denominator == 1 or n % denominator == 0
        if denominator == 1:
            assert (abs(x), abs(y)) == (abs(z), abs(w))
        else:
            for p, _ in fmpz(denominator).factor():
                assert p % 8 in (1, 3)
                assert p % 8 == 1 or (a % p == d % p == 0)
            stats["nonintegral ratios"] += 1
        stats["ratios"] += 1
        stats["distinct positive points"] += (abs(x), abs(y)) != (abs(z), abs(w))


def boundary(points, v, stats):
    fixed = paired = outside = 0
    for x in points:
        image = reflect(x, v)
        if image is None or image not in points:
            outside += 1
        elif image == x:
            fixed += 1
        else:
            assert reflect(image, v) == x
            paired += 1
    assert paired % 2 == 0 and len(points) == fixed+paired+outside
    assert (fixed+outside) % 2 == len(points) % 2
    stats["involutions"] += 1
    stats["interior pairs"] += paired//2
    stats["fixed"] += fixed
    stats["boundary"] += outside
    stats["lost parity"] += outside % 2


def toy_lines():
    for a, z, first, period in even_lines():
        yield a, [z*(first+18*i) for i in range(period)]
    for a, period in ((255, 8), (511, 16), (1023, 32)):
        yield a, [8*(1+2*i) for i in range(period)]


def planted_normals(rows):
    occupied = [sorted(row) for row in rows if row]
    if not occupied:
        return
    first = occupied[0][0]
    yield "fixed", (first[1], -first[0], 0)
    if len(occupied) >= 2:
        yield "cross", minus(first, occupied[1][0])
    for row in occupied:
        if len(row) > 1:
            yield "same", minus(row[0], row[1])
            break


def signed_checks(orientations, v, stats):
    for x in orientations:
        image = reflect(x, v)
        stats["signed tests"] += 1
        if image not in orientations:
            continue
        if abs(dot(x, SLOPE)) != abs(dot(image, SLOPE)):
            stats["different labels"] += 1
            continue
        stats["same label"] += 1
        if dot(v, SLOPE) and any(cross(v, SLOPE)):
            sign = dot(image, SLOPE)//dot(x, SLOPE)
            normal = tuple((1-sign)*dot(v, v)*s-2*dot(v, SLOPE)*t
                           for s, t in zip(SLOPE, v))
            assert any(normal) and dot(normal, x) == 0
            stats["central returns"] += 1


def interchange():
    stats = Counter()
    signs = Counter()
    planted = defaultdict(Counter)
    planted_signs = Counter()
    times = Counter()
    maps = (AXES[2], *NORMALS)
    totals = {v: Counter() for v in maps}
    for a, ds in toy_lines():
        period = len(ds)
        begin = process_time()
        positive = [list(positive_points(a, d, stats)) for d in ds]
        times["input CPU"] += process_time()-begin
        rows = []
        signed = []
        for d, pairs in zip(ds, positive):
            same_label(a, d, pairs, stats)
            rows.append({(x, 2*y+d, 2*y-d) for x, y in pairs})
            signed.append(set(signed_images(d, pairs)))
            assert len(signed[-1]) == 8*len(rows[-1])
            assert all(dot(x, x) == a*a for x in signed[-1])
            stats["labels"] += 1
            stats["positive points"] += len(pairs)
        extra = list(planted_normals(rows))
        for start, stride in ((0, 1), (period-1, 3), (period//2, 5)):
            for length in sorted({1, max(period//2, 1), period}):
                indices = [(start+j*stride) % period for j in range(length)]
                selected = set().union(*(rows[i] for i in indices))
                stats["queries"] += 1
                stats["queried points"] += len(selected)
                assert len(selected) == sum(len(positive[i]) for i in indices)
                begin = process_time()
                for v in maps:
                    boundary(selected, v, totals[v])
                times["boundary CPU"] += process_time()-begin
                orientations = set().union(*(signed[i] for i in indices))
                for v in maps:
                    signed_checks(orientations, v, signs)
                for kind, v in extra:
                    boundary(selected, v, planted[kind])
                    signed_checks(orientations, v, planted_signs)
                occupied = [next(iter(rows[i])) for i in indices if rows[i]]
                if len(occupied) >= 2:
                    x, y = occupied[:2]
                    v = minus(x, y)
                    assert reflect(x, v) == y and reflect(y, v) == x
                    stats["adaptive exchanges"] += 1
    assert stats["adaptive exchanges"] and stats["distinct positive points"]
    assert totals[AXES[2]]["lost parity"]
    assert planted["same"]["interior pairs"] and planted["cross"]["interior pairs"]
    assert planted["fixed"]["fixed"] and planted_signs["central returns"]
    print("Wrapped lines and ratios", dict(stats), dict(times))
    print("Signed orientations", dict(signs))
    for v in maps:
        print("Normal, orbit census", v, dict(totals[v]))
    for kind, result in planted.items():
        print("Planted", kind, dict(result))
    print("Signed planted orientations", dict(planted_signs))


def height_checks():
    stats = Counter()
    for a, b, c, d in product(range(-4, 5), repeat=4):
        if gcd(a, b, c, d) != 1:
            continue
        norm = a*a+b*b+c*c+d*d
        rows = ((norm-2*(c*c+d*d), 2*(b*c-a*d), 2*(b*d+a*c)),
                (2*(b*c+a*d), norm-2*(b*b+d*d), 2*(c*d-a*b)),
                (2*(b*d-a*c), 2*(c*d+a*b), norm-2*(b*b+c*c)))
        common = gcd(norm, *(x for row in rows for x in row))
        assert common in (1, 2, 4)
        assert all(dot(x, y) == (i == j)*norm**2
                   for i, x in enumerate(rows) for j, y in enumerate(rows))
        assert (rows == tuple(zip(*rows))) == (a == 0 or b == c == d == 0)
        stats["primitive tuples"] += 1
        stats["full denominator errors"] += common > 1
        if not a:
            assert common == gcd(norm, 2)
            stats["primitive normals"] += 1
    assert stats["full denominator errors"]
    print("Quaternion and reflection controls", dict(stats))


def target_bounds():
    n = 2*K_BITS+1
    # 2^13 <= p < 2^25 costs at most one extra bit per prime.
    assert 64**25 < 2*63**25 and 5**3 < 2**7
    small = 2_063_689+6*2**13
    signed = 3+(2*n+24)//25
    circle = 3+small+(8*n+6+24)//25
    central = 3+(7*n+77)//78
    scan = W.bit_length()-1
    axis_loss = INDEX_BITS-signed-1-circle-2*scan
    map_cross = INDEX_BITS-signed-2*scan
    map_same = INDEX_BITS-central-1-scan
    assert axis_loss > 14_000_000 and min(map_same, map_cross)-1 > 67_000_000
    all_maps = min(map_same, map_cross)-1-11-2*34_000_000
    involutions = min(map_same, map_cross)-1-7-3*45_000_000//2
    assert all_maps >= 482_480 and involutions >= 982_484
    print("Bit caps: signed / label, circle, central", signed, circle, central)
    print("Saving exponents: common axis, fixed map cross, fixed map same",
          axis_loss, map_cross, map_same)
    print("Uniform exponents: height-limited maps, involutions", all_maps, involutions)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    circle_controls()
    pair_controls()
    interchange()
    height_checks()
    target_bounds()
    print("CPU excluding imports", process_time()-start)
