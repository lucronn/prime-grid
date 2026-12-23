"""Small exact checks of dyadic slope coverage and trace witnesses."""

from collections import Counter
from functools import lru_cache
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregularbilinear import line, universal


def dot(x, y):
    return x[0]*y[0]+x[1]*y[1]


def reduced(w, n):
    first, second = (1, w), (0, n)
    while True:
        if dot(first, first) > dot(second, second):
            first, second = second, first
        width = dot(first, first)
        if 2*abs(dot(first, second)) <= width:
            return first, second
        quotient = (2*dot(first, second)+width)//(2*width)
        second = (second[0]-quotient*first[0], second[1]-quotient*first[1])


def point(first, second, odd):
    a, b = first
    c, e = second
    inv = pow(a*e-b*c, -1, odd)
    x, y = e*inv % odd, -b*inv % odd
    if (a*x+c*y) % 2 == 0:
        if a % 2:
            x += odd
        else:
            y += odd
    return a*x+c*y, b*x+e*y


def square_product(seed, u, v):
    h, t = seed
    x, y = u*u+2*v*v, 2*u*v
    return h*x+2*t*y, t*x+h*y


def signed(t, d):
    return min(t % d, -t % d)


def slope_tests(stats):
    odd = 3*5*7*31
    for exponent in range(4, 13):
        d = 1 << exponent
        n = d//2
        for branch, seed in ((7, (1023, 511)), (1, (1025, 513))):
            assert seed[0]**2-2*seed[1]**2 == 524287
            roots = {a*a % (2*d): a for a in range(branch, d, 8)}
            ratios, classes = set(), set()
            for w in range(0, n, 2):
                h, t = square_product(seed, 1, w)
                r = t*pow(h, -1, d) % d
                assert r % 4 == 1
                ratios.add(r)
                a = roots[(d-1)*pow(1-2*r*r, -1, 2*d) % (2*d)]
                c = r*a % d
                assert (a*a-2*c*c) % (2*d) == d-1
                classes.add(signed(c, d))
                first, second = reduced(w, n)
                shortest = dot(first, first)
                assert dot(second, second)*shortest <= 4*n*n
                u, v = point(first, second, odd)
                assert u % 2 and (u % odd, v % odd) == (1, 0)
                assert (v-w*u) % n == 0
                assert max(abs(u), abs(v))**2*shortest <= (8*odd*n)**2
                hh, tt = square_product(seed, u, v)
                assert hh % 8 == branch
                multiplier = a*pow(hh, -1, d) % d
                assert multiplier % 8 == 1 and tt*multiplier % d == c
                stats["joint slope checks"] += 1
            assert len(ratios) == len(classes) == d//4
        bound = max(2, isqrt(n)//4)
        bad = 0
        for w in range(0, n, 2):
            first, _ = reduced(w, n)
            short = dot(first, first) < bound**2
            direct = [u for u in range(1, bound) if u*u+signed(w*u, n)**2 < bound**2]
            assert short == bool(direct)
            bad += int(short)
            stats["missed even vector"] += int(short and not any(u % 2 for u in direct))
            stats["short-vector checks"] += 1
        assert 2*bad <= 16*bound**2


def witnesses(stats):
    terms = universal(2046)

    @lru_cache(None)
    def weights(h):
        return line(terms, h, stats, False)

    for seed in ((7, 3), (9, 5), (9, 1), (23, 15)):
        p = seed[0]**2-2*seed[1]**2
        assert p in (31, 79)
        for u in range(1, 25, 2):
            for v in range(-20, 21, 2):
                h, t = square_product(seed, u, v)
                norm = h*h-2*t*t
                assert norm == p*(u*u-2*v*v)**2
                if h >= 1024 or norm % 3 != 1:
                    continue
                row = weights(h)
                if gcd(u*u-2*v*v, p) != 1:
                    stats["missed common prime"] += int(row[t] % 2 == 0)
                    continue
                assert h % 8 == seed[0] % 8 and row[t] % 2 == 1
                stats["odd witnesses"] += 1
                for m in (64, 128, 256):
                    if 2*h >= m:
                        continue
                    assert sum(val for j, val in row.items() if (j-t) % m == 0) % 2 == 1
                    stats["isolated witnesses"] += 1
                    for d in (16, 32):
                        r = t*pow(h, -1, d) % d
                        target = next(a for a in range(h % 8, d, 8)
                                      if (a*a*(1-2*r*r)) % (2*d) == d-1)
                        lifts = [k for k in range(m//8) if pow(25, k, d)*h % d == target]
                        assert len(lifts) == m//d
                        actual = {t*pow(25, k, m) % m for k in lifts}
                        assert actual == set(range(target*r % d, m, d))
                        stats["transport cosets"] += 1


if __name__ == "__main__":
    stats = Counter()
    slope_tests(stats)
    witnesses(stats)
    assert stats["missed even vector"] and stats["missed common prime"]
    print("Witness checks", dict(stats))
