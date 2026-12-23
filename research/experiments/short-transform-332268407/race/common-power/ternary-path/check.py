"""Recover the endpoint w²+6y²=2^p−1 by exact conic arcs, using degree two."""
from collections import Counter
from itertools import product
import json
from math import gcd, isqrt
from pathlib import Path

from flint import fmpz, fmpz_mat, fmpz_poly


def auxiliary(n, a, b, x0, y0, dx, dy):
    # In basis 1,T,I,TI,I² use the common denominator 4ab(2c)².
    c = a*x0*x0 + b*y0*y0
    total = n + c
    scale = 4*a*b
    denominator = scale * (2*c)**2
    x = (x0*total, 2*b*y0, -x0)
    y = (y0*total, -2*a*x0, -y0)

    def linear(row):
        return [scale*2*c*t for t in row] + [0, 0]

    def quadratic(u, v):
        p, q, r = u
        s, t, z = v
        return [scale*p*s + q*t*(4*n*c-total*total),
                scale*(p*t+q*s),
                scale*(p*z+r*s) + q*t*2*total,
                scale*(q*z+r*t),
                scale*r*z - q*t]

    rows = [[denominator, 0, 0, 0, 0], linear(x), linear(y),
            quadratic(x, x), quadratic(x, y)]
    bound_i = a*dx*dx + b*dy*dy
    bound_t = y0*dx + x0*dy
    weights = [1, bound_t, bound_i, bound_t*bound_i, bound_i**2]
    matrix = fmpz_mat([[v*w for v, w in zip(row, weights)] for row in rows])
    reduced, transform = matrix.lll(transform=True)
    assert transform * matrix == reduced
    for i in range(5):
        if sum(abs(reduced[i, j]) for j in range(5)) < denominator:
            return [int(transform[i, j]) for j in range(5)]
    return None


def roots(n, a, b, coefficients):
    const, x, y, xx, xy = coefficients
    f = fmpz_poly([const, x, xx])
    g = fmpz_poly([y, xy])
    polynomial = b*f*f - fmpz_poly([n, 0, -a])*g*g
    assert polynomial
    return [int(root) for root, _ in polynomial.roots()]


def arcs(p):
    n = 2**p - 1
    points = set()
    stats = Counter()
    for a, b in [(1, 6), (6, 1)]:
        limit = isqrt(n // (2*a))
        stack = [(1, limit)]
        while stack:
            lo, hi = stack.pop()
            if lo == hi:
                stats["singletons"] += 1
                candidates = [lo]
            else:
                low_y = isqrt((n - a*hi*hi - 1)//b) + 1
                high_y = isqrt((n - a*lo*lo)//b)
                if low_y > high_y:
                    stats["empty"] += 1
                    continue
                x0, y0 = (lo + hi)//2, (low_y + high_y)//2
                coeff = auxiliary(n, a, b, x0, y0, hi-x0, high_y-y0)
                if coeff is None:
                    stats["splits"] += 1
                    stack.extend([(lo, x0), (x0+1, hi)])
                    continue
                stats["accepted"] += 1
                stats["longest"] = max(stats["longest"], hi-lo+1)
                candidates = roots(n, a, b, coeff)
            for x in candidates:
                if not lo <= x <= hi:
                    continue
                y = isqrt((n - a*x*x)//b)
                if a*x*x + b*y*y == n:
                    points.add((x, y) if a == 1 else (y, x))
    return points, dict(stats)


def direct(p):
    n = 2**p - 1
    found = set()
    for y in range(1, isqrt(n//6)+1, 2):
        w = isqrt(n-6*y*y)
        if w*w+6*y*y == n:
            found.add((w, y))
    return found


def paths(h):
    found = set()
    for word in product((-1, 1), repeat=h):
        x, y, z = 0, 1, 1
        for s in word:
            x, y, z = 2*z, x+s*y, x-3*s*y
        if abs(x+z) == 1:
            point = abs(x-z), abs(y)
            assert point not in found
            found.add(point)
    return found


def check(p):
    h = (p-3)//2
    found, stats = arcs(p)
    assert found == direct(p)
    if h <= 12:
        assert found == paths(h)
    primitive = sum(gcd(w, y) == 1 for w, y in found)
    assert primitive % 2 == int(fmpz(2**p-1).is_prime())
    return dict(p=p, half_words=2**h, representations=[list(pt) for pt in sorted(found)], primitive=primitive,
                arc_counts=stats)


if __name__ == "__main__":
    output = [check(p) for p in (5, 11, 13, 17, 19, 21, 23, 25, 27, 29, 31, 35)]
    path = Path(__file__).with_name("result.json")
    if path.exists():
        assert json.loads(path.read_text()) == output
    print(json.dumps(output, indent=2))
