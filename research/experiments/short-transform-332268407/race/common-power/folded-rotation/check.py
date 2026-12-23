"""Check local chart counts by enumeration and exact substitution."""

import json
from itertools import combinations


def points(m, d):
    scale = 1 << m
    residue = 2 if d % 8 == 3 else 0
    roots = {}
    for y in range(1, 2 * scale, 2):
        roots.setdefault(d * y * y % (2 * scale), []).append(y)
    for x in range(residue, 2 * scale, 4):
        for y in roots[(scale - 1 - x * x) % (2 * scale)]:
            yield x, y


def check_chart(m, d, extra, center, point):
    h = m + extra
    r = (h + 1) // 2
    step = 1 << r
    width = 1 << (h - r - 1)
    scale = 1 << m
    a, b = center
    x, y = point
    t = -a * pow(d * b, -1, width) % width
    u, remainder = divmod(x - a, step)
    assert remainder == 0
    w, remainder = divmod(y - b - step * t * u, step * width)
    assert remainder == 0
    assert (a + d * b * t) % width == 0
    constant = (a * a + d * b * b + 1) // scale
    linear = ((a + d * b * t) // width * u + d * b * w) << extra
    quadratic = (u * u + d * (t * u + width * w) ** 2) << (2 * r - m)
    assert scale * (constant + linear + quadratic) == x * x + d * y * y + 1


def check(m, d):
    block = list(points(m, d))
    assert len(block) == 1 << (m + 1)
    counts = []
    for extra in [0, 1]:
        h = m + extra
        step = 1 << ((h + 1) // 2)
        centers = {}
        for point in block:
            x, y = point
            center = centers.setdefault((x % step, y % 4), point)
            check_chart(m, d, extra, center, point)
        assert len(centers) == step // 2
        counts.append(len(centers))
    for (a, b), (x, y) in combinations(block, 2):
        distance = (x - a) ** 2 + d * (y - b) ** 2
        for extra in [0, 1]:
            h = m + extra
            step = 1 << ((h + 1) // 2)
            same = (x - a) % step == 0 and (y - b) % 4 == 0
            assert same == (distance % (1 << h) == 0)
        assert ((a * x + d * b * y + 1) % (1 << m) == 0) == same
    return {"m": m, "d": d, "points": len(block),
            "pairs": len(block) * (len(block) - 1) // 2,
            "polynomial_charts": counts[0], "matrix_charts": counts[1]}


rows = [check(m, d) for d in [3, 7] for m in range(4, 10)]
print(json.dumps({"points": sum(row["points"] for row in rows),
                  "pairs": sum(row["pairs"] for row in rows),
                  "checks": rows}, indent=2))
