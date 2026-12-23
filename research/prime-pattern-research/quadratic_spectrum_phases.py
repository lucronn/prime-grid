"""Exact dyadic phase histograms after centering the four real coordinates."""

from collections import Counter, defaultdict
from itertools import product
from math import gcd
from time import process_time

from quadratic_gaussian import bilinear
from quadratic_lift import gradient, seeds
from quadratic_middle_bounds import linear_lift
from quadratic_reverse import norm
from quadratic_stationary import contract, dot, reduced
from root_scale_lattice import exact


def impose_odd(point, scale, odd, target):
    inv = pow(scale, -1, odd)
    return tuple(x+scale*((a-x)*inv % odd) for x, a in zip(point, target))


def magnitude_square(phases, width):
    counts = Counter(phases)
    differences = Counter()
    for a, count in counts.items():
        for b, other in counts.items():
            differences[(a-b) % (2*width)] += count*other
    value, *tail = reduced(differences, width)
    assert not any(tail)
    return value


def correlations(grid, ratio, sign, counts):
    for i, j in product(range(ratio), repeat=2):
        hist = Counter((grid[(a+i) % ratio, (b+j) % ratio]-value) % (2*ratio)
                       for (a, b), value in grid.items())
        expected = 0
        if (i, j) == (0, 0):
            expected = ratio**2
        elif (i, j) == (ratio//2, 0):
            expected = sign*ratio**2
        assert reduced(hist, ratio) == [expected]+[0]*(ratio-1)
        counts["correlations"] += 1


def phase_grid(parent, points, h, m, odd, q, twist, flip, counts):
    ratio = h//m
    denominator = h*m*odd
    raw = tuple(twist*x+m*offset for x, offset in zip(parent, (0, flip, 1, 0)))
    w = impose_odd(raw, 2*m, odd, (1, -1, 0, -1))
    assert bilinear(w) % (m*odd) == 0
    assert (norm(w)+twist**2) % (2*m) == 0
    roots = [f for f in range(w[0] % 4, m, 4) if (norm(w)+f*f) % (2*m) == 0]
    assert roots == [twist % m]
    mask = tuple(x*pow(denominator, -1, q) % q for x in w)
    phases = {}
    for point in points:
        assert dot(w, point) % odd == 0
        direct = exact(denominator*dot(mask, point)-dot(w, point), q) % denominator
        reciprocal = -pow(q*odd, -1, h*m)*dot(w, point) % (h*m)
        assert direct == odd*reciprocal
        key = tuple((point[i]-parent[i])//m % ratio for i in (1, 2))
        phases[key] = reciprocal
        if key == (0, 0):
            origin = point
        counts["reciprocity"] += 1
    assert len(phases) == ratio**2
    anchor = phases[0, 0]
    grid = {key: exact(2*(value-anchor), m*m) % (2*ratio) for key, value in phases.items()}
    sign = (-1)**(bilinear(w)//m % 2 + int(ratio == 2))
    assert magnitude_square(grid.values(), ratio) == (1+sign)*ratio**2
    y = tuple(exact(a-twist*b, m) for a, b in zip(w, origin))
    contracted = contract(origin, m, twist, y, ratio, -pow(q*odd, -1, 2*ratio), counts)
    assert reduced(contracted, ratio) == reduced(Counter(grid.values()), ratio)
    counts["zero" if sign < 0 else "nonzero"] += 1
    if ratio <= 4:
        correlations(grid, ratio, sign, counts)
    if sign < 0 and ratio == 2:
        selected = [phase for (i, j), phase in grid.items() if i == 0]
        assert magnitude_square(selected, ratio) == 2
        counts["broken by seed choice"] += 1


def old_phases():
    counts = Counter()
    for h in (16, 32, 64, 128):
        for odd, q in ((3, 5), (7, 15)):
            groups = defaultdict(list)
            for r in seeds(h):
                point = linear_lift(r, h, -1, 0)
                point = impose_odd(point, h*h, odd, (0, 0, 1, 0))
                assert (norm(point)+1) % (h*h) == bilinear(point) % (h*odd) == 0
                for m in (8, 16, 32):
                    if m < h:
                        groups[m, tuple(x % m for x in r)].append(point)
            for (m, parent), points in groups.items():
                for twist, flip in product((1, 3), (0, 1)):
                    phase_grid(parent, points, h, m, odd, q, twist, flip, counts)
    print("Compatible lifts", dict(counts))


def finer_points(r, h, width):
    """One representative for each lift at Q = h²−1 and D = h modulo the signatures."""
    a, b, c, d = r
    u, v, w, x = gradient(r)
    inv = pow(a*x-d*u, -1, width)
    first = exact(h*h-1-norm(r), 2*h)
    second = exact(h-bilinear(r), h)
    for i, j in product(range(width), repeat=2):
        left = first-b*i-c*j
        right = second-v*i-w*j
        t = [(x*left-d*right)*inv % width, i, j, (a*right-u*left)*inv % width]
        error = first-dot(r, t)-h//2*norm(t)
        t[0] += width*(exact(error, width)*pow(a, -1, h//2) % (h//2))
        point = tuple(a+h*b for a, b in zip(r, t))
        assert (norm(point)+1-h*h) % (h*h*width) == 0
        assert (bilinear(point)-h) % (h*width) == 0
        yield point


def signature_phases():
    counts = Counter()
    for h, width in product((16, 32), (2, 4, 8)):
        for r in seeds(h):
            points = list(finer_points(r, h, width))
            counts["signature leaves"] += len(points)
            for m in (8, 16):
                if m >= h:
                    continue
                for e, t in product(range(4), repeat=2):
                    w = tuple(a+m*b for a, b in zip(r, (0, e, t, 0)))
                    base = dot(w, points[0])
                    values = [exact(dot(w, p)-base, h*m) for p in points]
                    square = magnitude_square((2*x % (2*width) for x in values), width)
                    radical = gcd(h//m, width)*gcd(2*h//m, width)
                    assert square in (0, radical*width**2)
                    counts["alias zero" if not square else "alias nonzero"] += 1
    print("Finer signatures", dict(counts))


if __name__ == "__main__":
    start = process_time()
    old_phases()
    signature_phases()
    print("Phase CPU", process_time()-start)
