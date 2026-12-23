"""Test adaptive angular covers of the full radial window for Gaussian norms."""

from collections import Counter
from math import isqrt
from random import Random
from time import process_time

from quadratic_line_radius_strip_annulus import (
    advance, ceil_div, determinant, disk_on_ray, dot, line_in_sector, reduce_plane,
)
from quadratic_line_radius_strip_octant import lattices, population


def ray_extremes(e, n, i, lo, hi):
    # Integer ceil of the minimum and floor of the maximum over the whole ray.
    d = e[0]*i-e[1]*n
    norm = n*n+i*i
    a = lo*d*d
    low = isqrt(a//norm)
    low += low*low*norm < a
    high = isqrt(hi*d*d//norm)
    return (low, high) if d >= 0 else (-high, -low)


def line_limits(e, n, i, j, lo, hi, stationary=True):
    a, b = ray_extremes(e, n, i, lo, hi)
    c, d = ray_extremes(e, n, j, lo, hi)
    low, high = min(a, c), max(b, d)
    if stationary and (n*e[0]+i*e[1])*(n*e[0]+j*e[1]) < 0:
        extremum = isqrt(hi*dot(e, e))
        if e[1] < 0:
            high = extremum
        else:
            low = -extremum
    return low, high


def line_count(line, n, i, j, lo, hi):
    origin, step = line
    delta = 4*step[0], 4*step[1]
    total = 0
    for r in range(4):
        base = advance(origin, step, r)
        if dot(base, base) % 8 == 5:
            total += (disk_on_ray(base, delta, n, i, hi, span=j-i)
                      -disk_on_ray(base, delta, n, i, lo-1, span=j-i))
    return total


def extend(lattice, n, i, lo, hi, stats):
    # Choose a rational box enclosing the *continuous* initial arc.
    origin, a, b = lattice
    width = (n*n+i*i)*(hi-lo)+hi
    e, transverse = reduce_plane(a, b, n, i, width, n*hi, stats)
    step, base = determinant(e, transverse), determinant(e, origin)

    def bounds(j):
        stats["range tests"] += 1
        left, right = line_limits(e, n, i, j, lo, hi)
        return ceil_div(left-base, step), (right-base)//step

    j = i+1
    low, high = bounds(j)
    assert high <= low
    end = n+1
    # Doubling keeps the total number of range tests linear in the grid length.
    while j < n:
        trial = min(n, i+2*(j-i))
        left, right = bounds(trial)
        if right > left:
            end = trial
            break
        j, low, high = trial, left, right
    while end > j+1:
        middle = (end+j)//2
        left, right = bounds(middle)
        if right > left:
            end = middle
        else:
            j, low, high = middle, left, right
    if high < low:
        return j, None
    line = advance(origin, transverse, low), e
    return j, line


def adaptive(source, n, lo, hi, stats):
    total = 0
    for lattice in source:
        i = 0
        while i < n:
            j, line = extend(lattice, n, i, lo, hi, stats)
            stats["arcs"] += 1
            if line is not None:
                stats["lines"] += 1
                points = line_count(line, n, i, j, lo, hi)
                total += points
                if points:
                    base, e = line
                    value = determinant(e, base)
                    left, right = line_limits(e, n, i, j, lo, hi, stationary=False)
                    if not left <= value <= right:
                        stats["lost without stationary"] += points
            i = j
    stats["points"] += total
    stats["wrong line flag"] += (total-stats["lines"]) % 2
    return total


def fixed(source, n, lo, hi, stats):
    total = 0
    for lattice in source:
        for i in range(n):
            line = line_in_sector(lattice, n, i, lo, hi, stats)
            if line is not None:
                total += line_count(line, n, i, i+1, lo, hi)
    return total


def compare(source, n, window, totals, expected=None):
    lo, hi = window[0], window[-1]
    stats = Counter()
    start = process_time()
    original = fixed(source, n, lo, hi, stats)
    fixed_cpu = process_time()-start
    stats["fixed reductions"] = stats.pop("reductions", 0)
    start = process_time()
    result = adaptive(source, n, lo, hi, stats)
    elapsed = process_time()-start
    assert result == original
    if expected is not None:
        assert result == expected
    stats.update({"cells": n*len(source), "queries": 1, "fixed ms": fixed_cpu*1000,
                  "adaptive ms": elapsed*1000})
    totals.update(stats)
    return stats


def small(a, P, totals):
    D, W, labels = population(a, P)
    source = list(lattices(W, labels[0]))
    cases = [labels[len(labels)//2:len(labels)//2+5]]
    if a <= 7:
        cases.extend([labels[:1], labels[-1:], labels[:8]])
    for window in cases:
        n = ceil_div(D+24*(len(window)-1), W)
        expected = 0
        for value in window:
            for x in range(1, isqrt(value)+1, 2):
                square = value-x*x
                expected += isqrt(square)**2 == square
        compare(source, n, window, totals, expected)


def large(a, totals):
    D, W, labels = population(a, 7)
    size = (labels.stop-1-labels.start)//labels.step+1
    value = labels[(3*size)//4]
    q = W*W//49
    z = 1+q*(9*pow(q, -1, 49) % 49)
    assert (z*z-value) % (W*W) == 0
    skew = ((z, 0), (W*W, 0), (0, W))
    rng = Random(1701+a)
    for _ in range(64):
        r = rng.randrange(W)
        t = z*pow(1+r*r, -1, W*W)
        x = (1-r*r)*t % (W*W)
        y = 2*r*t % (W*W)
        if x % 3 == 0 or x % 7 == 0:
            continue
        normal = ((x, y), (W*W, 0), (W*(-y*pow(x, -1, W) % W), W))
        e, _ = reduce_plane(*normal[1:], 1, 0, 1, 1, Counter())
        if 9*dot(e, e) >= W**3:
            break
    else:
        raise AssertionError("no normal lattice")
    assert (x*x+y*y-value) % (W*W) == 0
    for tag, lattice in (("normal", normal), ("skew", skew)):
        stats = compare([lattice], ceil_div(D, W), [value], totals)
        print("a, type, cells, arcs, lines, range tests, fixed/adaptive CPU ms", a, tag,
              *(stats[k] for k in ("cells", "arcs", "lines", "range tests")),
              round(stats["fixed ms"], 3), round(stats["adaptive ms"], 3))


if __name__ == "__main__":
    small_stats = Counter()
    for height, wheel in ((5, 7), (7, 7), (7, 1), (9, 7)):
        small(height, wheel, small_stats)
    print("Complete small queries", dict(small_stats))
    big = Counter()
    for height in (15, 19, 23):
        large(height, big)
    print("Larger individual lattices", dict(big))
