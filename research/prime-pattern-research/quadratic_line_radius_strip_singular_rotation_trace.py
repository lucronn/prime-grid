"""Dyadic transport of the singular parameter and a cubic-branch check."""

from collections import Counter
from fractions import Fraction
from math import isqrt

from quadratic_line_radius_strip_cubic_proof import log_bounds


def levels(limit):
    rows = [(0, 0, 1)]
    for j in range(1, limit+1):
        children = []
        for a, b, c in rows:
            for sign in (1, -1):
                x, y, z = 2*b, a+c, sign*(3*a-c)
                assert (z+sign*y) % 4 == 0 and y % 2 and z % 3
                assert 3*(x*x+y*y)+z*z == 4**j
                assert (y+sign*z)//4 == a
                children.append((x, y, z))
        assert len({(a, b, c) if c > 0 else (-a, -b, -c)
                    for a, b, c in children}) == 2**j
        rows = children
        yield rows


def odd_pairs(n, weight):
    count = 0
    for y in range(1, isqrt((n-1)//weight)+1, 2):
        rest = n-weight*y*y
        x = isqrt(rest)
        count += x % 2 and x*x == rest
    return count


def terminal_points(limit):
    table = {}
    for u in range(1, isqrt(limit//3)+1, 2):
        for y in range(1, isqrt((limit-3*u*u)//4)+1, 2):
            tail = 4*y*y+3*u*u
            for x in range(1, isqrt(limit-tail)+1, 2):
                table.setdefault(x*x+tail, []).append((x, y, u))
    return table


def replay(depths, exponents, planes):
    points = terminal_points(1024)
    stats = Counter()
    for j in depths:
        for b in exponents:
            H = 3**b
            B = 3*H*H
            for m in range(8, 1025, 8):
                A = 4**j*m
                if A % 9 != 1:
                    continue
                expected = Counter()
                for t in range(1, isqrt((A-1)//B)+1, 2):
                    n = A-B*t*t
                    assert n % 24 == 13
                    count = odd_pairs(n, 4)
                    divisor_parity = sum(n % d == 0 for d in range(1, isqrt(n)+1)) % 2
                    assert count % 2 == odd_pairs(n, 12) % 2 == divisor_parity
                    if count:
                        expected[t] = count
                    stats["positions"] += 1
                trace = Counter()
                plus = 0
                for x, y, u in points.get(m, ()):
                    hits = 0
                    for i, (a, v, c) in enumerate(planes[j]):
                        label = abs(a*x+2*v*y+c*u)
                        if label % H == 0:
                            trace[label//H] += 1
                            hits += 1
                            plus += i % 2 == 0
                    stats["terminal points"] += 1
                    stats["single"] += hits == 1
                    stats["multiple"] += hits > 1
                assert trace == expected
                stats["rows"] += 1
                stats["representations"] += sum(trace.values())
                answer = sum(trace.values()) % 2
                stats["odd"] += answer
                stats["omitted sign errors"] += answer != plus % 2
    assert 0 < stats["odd"] < stats["rows"] and stats["omitted sign errors"]
    print("depths, powers, replay", depths, exponents, dict(stats))


def cubic():
    B = 27
    cubes = {u**3: u for u in (1, 3, 5)}
    hits = []
    tests = 0
    for t in range(3, 32, 2):
        for other in range(1, t, 2):
            for x in range(1, 126, 2):
                a, b, c = other*other-t*t, 4*x, 4*B
                norm = a**3+b**3*x+c**3*x*x-3*a*b*c*x
                direct = x in cubes and (x+2*B*cubes[x])**2+B*other**2 == x*x+B*t*t
                assert (norm == 0) == direct
                tests += 1
                if direct:
                    hits.append((x, t, other))
    assert 0 < len(hits) < tests
    print("cubic tests, hits (x,t,t')", tests, hits)


def bounds():
    low2, high2 = log_bounds(Fraction(2))
    low3, high3 = log_bounds(Fraction(3))
    assert 110_730_943 < 69_863_447*low3/high2 < 69_863_447*high3/low2 < 110_730_944
    assert 104_795_157-45 > 69_863_447
    assert 50 < 2**6 and sum(4**j for j in range(1, 23)) < 2**45
    radius, population = 166_096_416, 220_686_900
    per_line = radius-110_730_943+3
    collision = population-(per_line+38+45+6)
    branch = population-(radius+1+38+2+6)
    assert collision >= 165_321_300 and branch > 54_590_400
    print("negative log2 bounds for rotation collisions and unit branch degree", collision, branch)


if __name__ == "__main__":
    bounds()
    planes = dict(enumerate(levels(10), 1))
    print("plane prefixes", sum(map(len, planes.values())))
    replay((1, 2, 3, 4, 5), (1, 2, 3), planes)
    replay((6,), (4,), planes)
    cubic()
