"""Group sign choices at both radii, with exact half-open Gaussian sectors."""

from bisect import bisect_right
from collections import Counter, defaultdict
from itertools import product
from math import gcd, isqrt, prod
from time import process_time

from quadratic_line_radius_strip_annulus import (
    advance, ceil_div, determinant, disk_on_ray, dot, project, reduce_plane,
)
from quadratic_line_radius_strip_octant import population, reference
from quadratic_line_radius_strip_tangents import (
    directions, disk_pairs, half_list, join, planted_direction,
)


def kernel(W, powers, parts, residue):
    x, z = join(parts, powers)
    x, y = x % W, 2*z % W
    carry, rem = divmod(residue-x*x-y*y, W)
    assert rem == 0
    factor = 1+W*(carry*pow(2*residue, -1, W) % W)
    origin = x*factor, y*factor
    g = gcd(x, W)
    h = W//g
    slope = -y*pow(x//g, -1, h) % h
    changes = []
    for q in powers:
        other = (W//q)**2
        delta = -2*other*pow(other, -1, q*q)
        changes.append((delta*origin[0], delta*origin[1]))
    return origin, (W*h, 0), (W*slope, W*g), changes


def prefix_groups(centers, queries, score, threshold):
    """Disjoint products for score(center)+score(query) >= threshold."""
    ordered = sorted(centers, key=score, reverse=True)
    keys = [-score(point) for point in ordered]
    products = defaultdict(list)
    for point in queries:
        end = bisect_right(keys, score(point)-threshold)
        while end:
            start = end & (end-1)
            products[start, end].append(point)
            end = start
    for (start, end), side in products.items():
        yield ordered[start:end], side


def mod_four(points):
    groups = defaultdict(list)
    for x, y in points:
        groups[x % 4, y % 4].append((x, y))
    return groups


def clipped_pairs(left, right, n, i, low, high, block, counts):
    def lower(point):
        x, y = point
        return n*y-i*x

    def upper(point):
        return point[0]-lower(point)

    total = 0
    for left1, right1 in prefix_groups(left, right, lower, 0):
        for left2, right2 in prefix_groups(left1, right1, upper, 1):
            counts["ray groups"] += 1
            residues = mod_four(right2)
            for (x, y), points in mod_four(left2).items():
                centers = [(-u, -v) for u, v in points]
                for a, b in ((1, 2), (3, 2), (2, 1), (2, 3)):
                    side = residues.get(((a-x) % 4, (b-y) % 4))
                    if not side:
                        continue
                    counts["residue groups"] += 1
                    total += disk_pairs(centers, side, high, block, counts)
                    total -= disk_pairs(centers, side, low-1, block, counts)
    return total


def bounds(vector, n, i, box):
    projected = project(vector, n, i)
    values = [determinant(projected, point) for point in box]
    return min(values), max(values)


def prepare(data, n, i, low, high, counts):
    origin, first, second, changes = data
    a, b = reduce_plane(first, second, n, i, 1, n, counts)
    area = determinant(a, b)
    cut = len(changes)//2
    left = half_list(origin, changes[:cut], a, b, area)
    right = half_list((0, 0), changes[cut:], a, b, area)
    counts["partial entries"] += len(left)+len(right)
    counts["directions x sectors"] += 1
    counts["signs x sectors"] += len(left)*len(right)
    scale = n*n+i*i
    u0 = isqrt(max(0, scale*low-high))
    u0 += u0*u0 < scale*low-high
    u1 = isqrt(scale*high)
    box = list(product((u0, u1), (0, isqrt(high))))
    alpha = bounds((-b[0], -b[1]), n, i, box)
    beta = bounds(a, n, i, box)
    return a, b, area, left, right, scale, alpha, beta


def shifts(vector, interval, sides, area, scale):
    low, high = interval
    minimum = sum(min(determinant(vector, p) for p in side) for side in sides)
    maximum = sum(max(determinant(vector, p) for p in side) for side in sides)
    return range(ceil_div(low-maximum*scale, area*scale),
                 1+(high-minimum*scale)//(area*scale))


def grouped(data, n, i, low, high, counts):
    a, b, area, left, right, scale, alpha, beta = data
    along = shifts((-b[0], -b[1]), alpha, (left, right), area, scale)
    across = shifts(a, beta, (left, right), area, scale)
    block = 1
    while block**3 < len(right):
        block += 1
    total = 0
    for h, j in product(along, across):
        counts["translations"] += 1
        moved = [advance(advance(point, a, h), b, j) for point in left]
        total += clipped_pairs(moved, right, n, i, low, high, block, counts)
    return total


def shared(data, n, i, low, high, counts):
    a, b, area, left, right, scale, _, beta = data
    step = 4*a[0], 4*a[1]
    result = 0
    for p, q in product(left, right):
        base = advance(p, q, 1)
        offset = scale*determinant(a, base)
        first = ceil_div(beta[0]-offset, scale*area)
        last = (beta[1]-offset)//(scale*area)
        for j in range(first, last+1):
            counts["control lines"] += 1
            origin = advance(base, b, j)
            for r in range(4):
                point = advance(origin, a, r)
                if dot(point, point) % 8 == 5:
                    result += disk_on_ray(point, step, n, i, high)
                    result -= disk_on_ray(point, step, n, i, low-1)
    return result


def check_sector(data, n, i, low, high, counts, times):
    start = process_time()
    lists = prepare(data, n, i, low, high, counts)
    times["setup"] += process_time()-start
    start = process_time()
    amount = grouped(lists, n, i, low, high, counts)
    times["grouped"] += process_time()-start
    start = process_time()
    expected = shared(lists, n, i, low, high, counts)
    times["shared"] += process_time()-start
    assert amount == expected
    counts["points"] += amount
    return amount


def check(a, primes, counts, times):
    P = prod(primes)
    D, W, labels = population(a, P)
    if not labels:
        counts["empty populations"] += 1
        return
    source = reference(labels, a, counts)
    middle = max(0, (len(labels)-5)//2)
    powers = (W//P, *primes)
    for window in (labels[:1], labels[-1:], labels[middle:middle+5]):
        counts["windows"] += 1
        n = ceil_div(D+24*(len(window)-1), W)
        start = process_time()
        kernels = [kernel(W, powers, group, window[0]) for group in directions(powers, window[0])]
        times["setup"] += process_time()-start
        total = sum(check_sector(data, n, i, window[0], window[-1], counts, times)
                    for data in kernels for i in range(n))
        assert total == sum(source(label) for label in window)


def planted():
    primes = (5, 7, 11, 13, 17, 19, 23, 29, 31)
    P = prod(primes)
    D, W, labels = population(53, P)
    powers = (W//P, *primes)
    counts, times = Counter(), Counter()
    start = process_time()
    data = kernel(W, powers, planted_direction(powers), labels[0])
    times["setup"] += process_time()-start
    origin, first, second, _ = data
    a, b = reduce_plane(first, second, 1, 0, 1, 1, Counter())
    radius = isqrt(D**3//3)
    target = 4*radius//5, 2*radius//5
    delta = advance(target, origin, -1)
    h = determinant(delta, b)//W**3
    j = determinant(a, delta)//W**3
    point = advance(advance(origin, a, h), b, j)
    for s, t in product(range(4), repeat=2):
        x, y = advance(advance(point, a, s), b, t)
        if x*x+y*y in labels and x > y > 0:
            break
    else:
        raise AssertionError("missing planted point")
    center = (x*x+y*y-labels[0])//labels.step
    window = labels[center-2:center+3]
    assert len(window) == 5
    n = ceil_div(D+96, W)
    index = n*y//x
    assert 0 < index < n-1
    amounts = [check_sector(data, n, i, window[0], window[-1], counts, times)
               for i in range(index-1, index+2)]
    assert amounts[1] >= 1
    print("Plant, sectors, count", n, amounts, dict(counts), milliseconds(times))


def grid():
    left = list(product(range(-3, 4), repeat=2))
    right = list(product(range(-4, 5), repeat=2))
    for n in (1, 2, 5):
        for i in range(n):
            for low, high in ((5, 5), (5, 13), (13, 29), (29, 53)):
                expected = 0
                for p, q in product(left, right):
                    x, y = advance(p, q, 1)
                    norm = x*x+y*y
                    expected += low <= norm <= high and norm % 8 == 5 and 0 <= n*y-i*x < x
                assert clipped_pairs(left, right, n, i, low, high, 4, Counter()) == expected


def milliseconds(times):
    return {key: round(1000*t, 3) for key, t in times.items()}


if __name__ == "__main__":
    grid()
    stats, timing = Counter(), Counter()
    for height, wheels in ((5, [(), (7,), (5, 7)]), (7, [(7,), (5, 7)])):
        for factors in wheels:
            check(height, factors, stats, timing)
    print("Small populations", dict(stats), milliseconds(timing))
    planted()
