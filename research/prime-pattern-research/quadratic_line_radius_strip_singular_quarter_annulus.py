"""Thin annuli for choosing among the planes of a Riesel section."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from math import gcd, isqrt


def geometry():
    h = 55_365_471
    hidden = h+256
    assert 5+48_574_161+6_790_000+hidden < 2*h-12
    assert 6_790_000+hidden < 171_000_000
    assert 6*F(1, 2)*(F(1, 8)+6*F(1, 2)**2/8) < 1
    assert 6*F(4, 5)*(F(1, 8)+6*F(4, 5)**2/8) < F(17, 5)
    assert F(17, 5)**2 < 12
    assert 4+4*F(22, 7)/64 < 5
    assert 40*(F(1, 64)+F(1024, 4096**2)) < 1
    n = 7_460_379
    assert 17*n < 2**27 and 27+32+67-256 == -130
    print("Hidden bits, revealed bits, worst excess fraction",
          hidden, 171_000_000-hidden, float(40*(F(1, 64)+F(1024, 4096**2))))


def sector(h, x, y):
    a, b = sorted((abs(x), abs(y)))
    # Assign a diagonal to the last sector in its half-quadrant.
    return x < 0, y < 0, abs(x) > abs(y), min(2*h-1, 2*h*a//b)


def directions(h, a, b):
    limit = h//64
    for u in range(limit//a+1):
        for v in range(-limit//b, limit//b+1):
            if (u or v > 0) and gcd(u, v) == 1:
                x, y = a*u, b*v
                if x*x+y*y <= limit*limit:
                    yield x, y


def shell(h, a, b, shift, r, stats):
    delta = h*h//4096
    lower = r*r
    upper = lower+delta
    assert a*b >= h and min(a, b) >= 1
    assert h*h <= 1024*r and upper <= 36*h**4
    off_x, off_y = shift
    groups = defaultdict(list)
    end = isqrt(upper)
    for y in range(off_y+b*((-end-off_y+b-1)//b), end+1, b):
        lo = isqrt(max(0, lower-y*y-1))+1 if lower > y*y else 0
        hi = isqrt(upper-y*y)
        assert lo == 0 or (lo-1)**2+y*y < lower <= lo**2+y*y
        assert hi*hi+y*y <= upper < (hi+1)**2+y*y
        for left, right in ((lo, hi), (-hi, -max(1, lo))):
            first = left+(off_x-left) % a
            for x in range(first, right+1, a):
                assert lower <= x*x+y*y <= upper
                groups[sector(h, x, y)].append((x, y))
    heavy = set()
    excess = 0
    count = 0
    for points in groups.values():
        count += len(points)
        if len(points) <= 2:
            continue
        excess += len(points)-2
        stats["heavy sectors"] += 1
        x, y = points[0]
        dx, dy = points[1][0]-x, points[1][1]-y
        assert all(dx*(v-y) == dy*(u-x) for u, v in points)
        g = gcd(dx//a, dy//b)
        if dx < 0 or (not dx and dy < 0):
            g = -g
        heavy.add((dx//g, dy//g))
    possible = set(directions(h, a, b))
    assert heavy <= possible and len(groups) <= 16*h
    inv = sum(F(1, isqrt(x*x+y*y)) for x, y in possible)
    assert inv < 5
    assert excess <= 8*inv*(isqrt(delta)+F(delta*delta, r*a*b)) < h
    assert count <= 32*h+excess
    stats["annuli"] += 1
    stats["points"] += count
    stats["excess"] += excess
    stats["longest"] = max(stats["longest"], max(map(len, groups.values()), default=0))


def miniature(heights):
    stats = Counter()
    for h in heights:
        for a, b in ((1, h), (5, 5*((h+24)//25))):
            for shift in ((0, 0), (a//2, b//3)):
                for r in (h*h//64, h*h, h*h+1):
                    shell(h, a, b, shift, r, stats)
    assert stats["excess"] and stats["longest"] > 2
    print("Heights", heights, dict(stats))


def direction_checks():
    checks = nontrivial = 0
    for h in (128, 256, 512, 1024, 2048, 4096, 8192):
        for a in range(1, isqrt(h)+1):
            b = (h+a-1)//a
            # Independent scan tests collinearity and both signs.
            brute = set()
            cutoff = h//64
            for x in range(0, cutoff+1, a):
                for y in range(-(cutoff//b)*b, cutoff+1, b):
                    if (x > 0 or y > 0) and x*x+y*y <= cutoff**2:
                        divisor = gcd(x//a, y//b)
                        brute.add((x//divisor, y//divisor))
            assert set(directions(h, a, b)) == brute
            assert sum(F(1, isqrt(x*x+y*y)) for x, y in brute) < 5
            checks += 1
            nontrivial += len(brute) > 1
    assert nontrivial
    print("Direction sets, multidirectional", checks, nontrivial)


if __name__ == "__main__":
    geometry()
    direction_checks()
    miniature((128, 256, 512))
    miniature((1024, 2048))
