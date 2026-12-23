"""Check the CM coefficient with direct integral quaternions and small matrices."""

from collections import Counter, defaultdict
from functools import cache
from math import gcd, isqrt, prod

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarybridge import factors
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycyclic import primitive
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryrough import ordinary


def eta_four(limit):
    # Multiply by each linear binomial four times, retaining integer signs.
    row = [1]+[0]*((limit-1)//6)
    for step in range(1, len(row)):
        for _ in range(4):
            for n in range(len(row)-1, step-1, -1):
                row[n] -= row[n-step]
    return lambda n: row[(n-1)//6] if n % 6 == 1 else 0


def mobius(n):
    exponents = factors(n)
    return 0 if max(exponents.values(), default=0) > 1 else (-1)**len(exponents)


def cyclic(coefficient, n):
    return sum(mobius(d)*coefficient(n//(d*d)) for d in range(1, isqrt(n)+1)
               if n % (d*d) == 0)


@cache
def active(a, b, c, d):
    # Projective labels infinity, 0, 1, 2 correspond to 0, 1, omega, omega^2.
    # Basis matrices I, i, j=T i T^-1 and T. The last is translation by 1.
    u, v = (a+2*c+d) % 3, (b+2*c+d) % 3
    w, z = (2*b+2*c) % 3, (a+c+d) % 3
    assert (u*z-v*w) % 3 == 1

    def image(x, y):
        top, bottom = (u*x+v*y) % 3, (w*x+z*y) % 3
        return 0 if bottom == 0 else 1+top*bottom % 3

    slope = image(1, 0) ^ image(0, 1)
    differential = ((a+b+c) % 2)+2*(d % 2)
    assert slope and differential
    return slope != differential


def enumerate_norm(n):
    # Twice the four Hamilton coordinates, with the last sign chosen positive on T.
    radius = isqrt(4*n)
    pairs = defaultdict(list)
    for x in range(-radius, radius+1):
        bound = isqrt(4*n-x*x)
        for y in range(-bound, bound+1):
            if (x-y) % 2 == 0:
                pairs[x*x+y*y].append((x, y))
    count = Counter()
    for total, first in pairs.items():
        for x, y in first:
            for z, d in pairs.get(4*n-total, ()):
                if (x-d) % 2:
                    continue
                a, b, c = (x+d)//2, (y-d)//2, (z-d)//2
                assert a*a+b*b+c*c+d*(d-a+b+c) == n
                hit = active(a % 6, b % 6, c % 6, d % 6)
                count["all"] += 1
                count["hits"] += hit
                if gcd(a, b, c, d) == 1:
                    count["cyclic"] += 1
                    count["active"] += hit
    assert all(value % 24 == 0 for value in count.values())
    return tuple(count[key]//24 for key in ("all", "hits", "cyclic", "active"))


def check():
    coefficient = eta_four(4095)
    stats = Counter()
    for n in range(7, 4096, 24):
        raw, corrected = coefficient(n), cyclic(coefficient, n)
        assert raw % 4 == corrected % 4 == 0
        assert raw//4 % 2 == ordinary(n)
        assert corrected//4 % 2 == primitive(n)
        stats["levels"] += 1
        stats["parity changes"] += (raw-corrected) % 8 != 0
        if n > 343:
            continue
        all_count, all_hits, groups, hits = enumerate_norm(n)
        expected = prod((p+1)*p**(e-1) for p, e in factors(n).items())
        assert groups == expected
        assert 2*(all_count-raw) == 3*all_hits
        assert 2*(groups-corrected) == 3*hits
        assert hits % 8 == 0 and hits//8 % 2 == primitive(n)
        if n in (7, 31, 55, 175, 343):
            print(n, "eta", raw, corrected, "kernels", groups, "active", hits)
        stats["quaternions"] += 24*all_count
        stats["cyclic kernels"] += groups
        stats["active"] += hits
    print("Integer replay", dict(stats))


if __name__ == "__main__":
    check()
