"""Exact arbitrary prefixes of a signed Gaussian section via triangles and caps."""

from collections import Counter
from itertools import product
from math import isqrt
from time import process_time

from pell import floor_sum
from quadratic_line_radius_strip_annulus import (
    advance, ceil_div, cosets, disk_on_ray, dot, line_in_sector, norm_label, turn,
)
from quadratic_line_radius_strip_stream import half_sweep


def lower_envelope(options, index):
    # Choose the first minimizing fraction in case of a tie.
    a, b, m = options[index]
    for k, (c, d, q) in enumerate(options):
        if k != index:
            yield a*q-c*m, d*m-b*q-int(k < index)


def triangle(lattice, n, i, cutoff, W, counts):
    # Vertex is at the origin, left side closed and right side open.
    inequalities = ((i, -n, 0), (-i-1, n, -1), (n, i, cutoff))
    origin, first, second = lattice
    fixed = []
    upper, negative_lower = [], []
    for a, b, c in inequalities:
        normal = (a, b)
        slope = dot(normal, first)
        vertical = dot(normal, second)
        limit = c-dot(normal, origin)
        if not vertical:
            fixed.append((slope, limit))
        else:
            options = upper if vertical > 0 else negative_lower
            options.append((-slope, limit, abs(vertical)))
    total = 0
    for left, right in product(range(len(upper)), range(len(negative_lower))):
        a, b, m = upper[left]
        c, d, q = negative_lower[right]
        # Upper plus negative lower must be nonnegative.
        limits = fixed+[(-a*q-c*m, b*q+d*m)]
        limits.extend(lower_envelope(upper, left))
        limits.extend(lower_envelope(negative_lower, right))
        lo, hi = -W//2, W//2-1
        for slope, limit in limits:
            if slope > 0:
                hi = min(hi, limit//slope)
            elif slope < 0:
                lo = max(lo, ceil_div(-limit, -slope))
            elif limit < 0:
                hi = lo-1
                break
        if lo <= hi:
            size = hi-lo+1
            total += size+floor_sum(size, m, a, a*lo+b)+floor_sum(size, q, c, c*lo+d)
            counts["floor sums"] += 2
    return total


def enumerate_triangle(lattice, n, i, cutoff, W):
    origin, first, second = lattice
    total = 0
    for d in range(-W//2, W//2):
        point = advance(origin, first, d)
        for t in range(-W-3, W+4):
            x, y = advance(point, second, t)
            total += 0 <= n*y-i*x < x and n*x+i*y <= cutoff
    return total


def disk(X, limit, stats):
    W = isqrt(X//32)
    n = 1 << ((W.bit_length()+2)//3)
    inside = boundary = 0
    for lattice in cosets(X, W):
        for _ in range(4):
            for i in range(-n, n):
                stats["sectors"] += 1
                cutoff = isqrt((n*n+i*i-1)*limit)
                part = triangle(lattice, n, i, cutoff, W, stats)
                if X <= 512:
                    assert part == enumerate_triangle(lattice, n, i, cutoff, W)
                    stats["direct triangles"] += 1
                inside += part
                line = line_in_sector(lattice, n, i, limit, limit, stats)
                if line is not None:
                    stats["cap lines"] += 1
                    boundary += disk_on_ray(*line, n, i, limit, cutoff+1)
            lattice = tuple(map(turn, lattice))
    stats["wrong without cap"] += boundary % 2
    stats["wrong without interior"] += inside % 2
    stats["inside"] += inside
    stats["cap"] += boundary
    return inside+boundary


def check(a, totals):
    X = 2**a
    J = X//8-1
    table = [0]*(J+1)
    for pair in half_sweep(X):
        for h in pair:
            if h <= J:
                table[h] += 1
    stops = list(range(J+1)) if a <= 9 else [0, J//4, J//2, J//2+1, 3*J//4, J]
    stats = Counter()
    start = process_time()
    result = [disk(X, norm_label(X, J-h), stats) for h in stops]
    elapsed = process_time()-start
    assert result == [sum(table[:h+1]) for h in stops]
    stats["prefixes"] = len(stops)
    totals.update(stats)
    print("Height, prefixes, sectors, floor sums, caps, whole count, CPU ms", a,
          len(stops), stats["sectors"], stats["floor sums"], stats["cap lines"],
          result[-1], round(1000*elapsed, 3))


if __name__ == "__main__":
    grand = Counter()
    for exponent in range(7, 18, 2):
        check(exponent, grand)
    assert grand["wrong without cap"] and grand["wrong without interior"]
    print("Checks", dict(grand))
