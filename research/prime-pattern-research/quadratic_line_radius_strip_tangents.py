"""Count squared-wheel tangent signs by two CRT lists and disk queries."""

from bisect import bisect_left, bisect_right
from collections import Counter
from functools import cmp_to_key
from itertools import accumulate, combinations, product
from math import gcd, isqrt, prod
from random import Random
from time import process_time

from quadratic_line_radius_strip_annulus import (
    advance, ceil_div, determinant, dot, reduce_plane,
)
from quadratic_line_radius_strip_square_line import (
    direct, disk_line, lift, low_pairs, parameters, through,
)


def arc_compare(left, right):
    """Compare c + sqrt(u) and d + sqrt(v) without rounding."""
    c, u = left
    d, v = right
    if c < d:
        return -arc_compare(right, left)
    gap = c-d
    rest = v-u-gap*gap
    if rest < 0:
        return 1
    delta = 4*gap*gap*u-rest*rest
    return (delta > 0)-(delta < 0)


def slab_cuts(centers, limit):
    radius = isqrt(limit)
    cuts = set()
    for x, _ in centers:
        cuts.update((x-radius, x+radius+1))
    for (x, y), (u, v) in combinations(centers, 2):
        square = (x-u)**2+(y-v)**2
        if not 0 < square <= 4*limit:
            continue
        numerator = (y-v)**2*(4*limit-square)
        lower = isqrt(numerator//square)
        upper = lower+(lower*lower*square < numerator)
        for critical in ((x+u+lower)//2, (x+u-upper)//2):
            cuts.update((critical, critical+1))
    return sorted(cuts)


def below(arcs, x, y, limit, sign):
    start, stop = 0, len(arcs)
    while start < stop:
        middle = (start+stop)//2
        u, v = arcs[middle]
        gap = sign*(y-v)
        if gap > 0 and gap*gap > limit-(x-u)**2:
            start = middle+1
        else:
            stop = middle
    return start


def disk_pairs(centers, queries, limit, block, stats):
    """Queries are sorted by x. Each slab orders both sets of semicircles."""
    total = 0
    for index in range(0, len(centers), block):
        group = centers[index:index+block]
        cuts = slab_cuts(group, limit)
        previous = None
        stats["block queries"] += len(queries)
        for x, y in queries:
            slab = bisect_right(cuts, x)
            if slab != previous:
                previous = slab
                stats["occupied slabs"] += 1
                active = [(u, v) for u, v in group if (x-u)**2 <= limit]
                key = cmp_to_key(arc_compare)
                upper = sorted(active, key=lambda t: key((t[1], limit-(x-t[0])**2)))
                lower = sorted(active, key=lambda t: key((-t[1], limit-(x-t[0])**2)))
            total += len(active)-below(upper, x, y, limit, 1)-below(lower, x, y, limit, -1)
    return total


def reduce_point(point, a, b, area):
    i = determinant(point, b)//area
    j = determinant(a, point)//area
    return advance(advance(point, a, -i), b, -j)


def half_list(initial, changes, a, b, area):
    points = [reduce_point(initial, a, b, area)]
    for change in changes:
        points += [reduce_point(advance(p, change, 1), a, b, area) for p in points]
    return sorted(points)


def prepare_direction(W, residue, powers, pair, stats):
    origin, first, second = lift(W, residue, *pair)
    a, b = reduce_plane(first, second, 1, 0, 1, 1, stats)
    area = determinant(a, b)
    changes = []
    for q in powers:
        other = 4*(W//q)**2
        delta = -2*other*pow(other, -1, q*q)
        changes.append((delta*origin[0], delta*origin[1]))
    cut = len(changes)//2
    left = half_list(origin, changes[:cut], a, b, area)
    right = half_list((0, 0), changes[cut:], a, b, area)
    stats["partial entries"] += len(left)+len(right)
    block = 1
    while block**3 < len(right):
        block += 1
    return a, b, area, left, right, block


def grouped_disk(data, limit, stats):
    a, b, area, left, right, block = data
    length = dot(a, a)
    bound = isqrt(length*limit)
    assert 2*bound < area
    intercepts = sorted(determinant(a, point) for point in right)
    hits = 0
    for point in left:
        for j in (0, -1, -2):
            offset = determinant(a, point)+j*area
            hits += bisect_right(intercepts, bound-offset)-bisect_left(intercepts, -bound-offset)
    if not hits:
        return 0, 0
    minimum = sum(min(dot(a, p) for p in side) for side in (left, right))
    maximum = sum(max(dot(a, p) for p in side) for side in (left, right))
    total = 0
    for j in (0, -1, -2):
        offset = dot(a, b)*j
        low = ceil_div(-bound-offset-maximum, length)
        high = (bound-offset-minimum)//length
        for i in range(low, high+1):
            stats["translations"] += 1
            shift = advance(advance((0, 0), b, -j), a, -i)
            centers = [advance(shift, p, -1) for p in left]
            total += disk_pairs(centers, right, limit, block, stats)
    return total, hits


def shared_control(data, radius, limits):
    a, b, area, left, right, _ = data
    length = dot(a, a)
    bound = isqrt(length*(radius*radius-1))
    slope = dot(a, b)
    totals = [0]*len(limits)
    side = [(determinant(a, p), dot(a, p)) for p in right]
    for point in left:
        offset = determinant(a, point)
        projection = dot(a, point)
        for height, along in side:
            j = ceil_div(-bound-offset-height, area)
            distance = offset+height+j*area
            if distance > bound:
                continue
            line = length, projection+along+j*slope, distance*distance
            for index, limit in enumerate(limits):
                totals[index] += through(line, limit)
    return totals


def join(parts, powers):
    W = prod(powers)
    coordinates = [1, 1]
    for q, local in zip(powers, parts):
        other = 4*W//q
        weight = other*pow(other, -1, q)
        for axis in (0, 1):
            coordinates[axis] += (local[axis]-1)*weight
    return tuple(t % (4*W) for t in coordinates)


def directions(powers, residue):
    choices = []
    for q in powers:
        choices.append([(x % q, z % q) for x, z in low_pairs(q, residue)
                        if (x % q, z % q) < (-x % q, -z % q)])
    yield from product(*choices)


def planted_direction(powers):
    rng = Random(161)
    parts = []
    for q in powers:
        t = rng.randrange(q)
        while gcd(1+t*t, q) > 1:
            t = rng.randrange(q)
        inverse = pow(1+t*t, -1, q)
        x, y = (1-t*t)*inverse % q, 2*t*inverse % q
        if q == 7:
            x, y = x-y, x+y
        parts.append((x % q, y*pow(2, -1, q) % q))
    return parts


def check(height, primes, grand, planted=False):
    wheel = prod(primes)
    radius, W, residue, step, first, size = parameters(height, wheel)
    powers = (W//wheel, *primes)
    stats = Counter()
    lengths = [1, size//2, size] if planted else list(range(size+1))
    limits = [first-1]+[first+(j-1)*step if j else first-1 for j in lengths]
    if not size:
        limits = [radius*radius-1]*len(limits)
    totals = [0]*len(limits)
    line_hits = [0]*len(limits)
    seeds = set()
    start = process_time()
    groups = [planted_direction(powers)] if planted else list(directions(powers, residue))
    setup = process_time()-start
    query = shared = control = 0
    for group in groups:
        start = process_time()
        data = prepare_direction(W, residue, powers, join(group, powers), stats)
        setup += process_time()-start
        start = process_time()
        observed = [grouped_disk(data, limit, stats) for limit in limits]
        query += process_time()-start
        start = process_time()
        ungrouped = shared_control(data, radius, limits)
        shared += process_time()-start
        assert ungrouped == [amount for amount, _ in observed]
        start = process_time()
        expected = [[0, 0] for _ in limits]
        for signs in product((-1, 1), repeat=len(powers)):
            parts = [(s*x, s*z) for (x, z), s in zip(group, signs)]
            pair = join(parts, powers)
            assert pair not in seeds
            seeds.add(pair)
            line = disk_line(lift(W, residue, *pair), radius*radius-1, Counter())
            if line is None:
                continue
            for result, limit in zip(expected, limits):
                result[0] += through(line, limit)
                result[1] += line[2] <= limit*line[0]
        assert observed == list(map(tuple, expected))
        control += process_time()-start
        for index, (amount, hits) in enumerate(observed):
            totals[index] += amount
            line_hits[index] += hits
    counts = [value-totals[0] for value in totals[1:]]
    if not planted:
        assert seeds == set(low_pairs(W, residue))
        labels = range(first, radius*radius, step)
        assert counts == list(accumulate(map(direct, labels), initial=0))
    stats["directions"] += len(groups)
    stats["seeds"] += len(seeds)
    stats["prefixes"] += len(counts)
    stats["empty ranges"] += size == 0
    stats["wrong transverse"] += sum((v-h+line_hits[0]) % 2 for v, h in zip(counts, line_hits[1:]))
    stats["wrong outer"] += sum((v-h) % 2 for v, h in zip(counts, totals[1:]))
    stats["setup us"] += round(setup*1e6)
    stats["query us"] += round(query*1e6)
    stats["shared us"] += round(shared*1e6)
    stats["control us"] += round(control*1e6)
    grand.update(stats)
    if planted:
        print("Ten primes, prefix counts", counts, dict(stats))


def grid():
    centers = [(-2, 0), (0, 0), (2, 0), (1, -3), (1, -3), (3, 4), (-3, 4)]
    queries = list(product(range(-7, 8), repeat=2))
    for limit in range(26):
        expected = sum((x-u)**2+(y-v)**2 <= limit for x, y in queries for u, v in centers)
        for block in (2, 4, 7):
            assert disk_pairs(centers, queries, limit, block, Counter()) == expected


if __name__ == "__main__":
    grid()
    for heights in (range(5, 9), [9]):
        grand = Counter()
        for a in heights:
            for factors in ((), (5,), (7,), (5, 7)):
                check(a, factors, grand)
        print("Heights", heights, dict(grand))
        assert grand["wrong transverse"] and grand["wrong outer"]
    check(161, (5, 7, 11, 13, 17, 19, 23, 29, 31), Counter(), planted=True)
