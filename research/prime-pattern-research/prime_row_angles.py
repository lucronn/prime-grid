"""Directed split-prime angles and an independent miniature rotated product."""

from collections import Counter
from itertools import product
from math import gcd, isqrt, prod

from flint import fmpz

from prime_cache_edges import actual_points


SCALE = 1 << 192
ANGLE_SCALE = 1 << 80


def half_cos(lo, hi):
    """Enclose cos(theta/2) from bounds on SCALE*cos(theta)."""
    return (isqrt((SCALE+lo)*SCALE//2),
            isqrt((SCALE+hi)*SCALE//2)+1)


def slope_bounds(lo, hi):
    """Enclose SCALE*tan(theta/2)/sqrt(3) by integer square roots."""
    def floor(c):
        return isqrt(SCALE**2*(SCALE-c)//(3*(SCALE+c)))
    return floor(hi), floor(lo)+1


def rounded_b(a, t):
    return 4*((a*t+2*SCALE)//(4*SCALE))


def directed_grid():
    primes = []
    proposals = []
    lo = hi = 0
    for j in range(16):
        lower, upper = slope_bounds(lo, hi)
        for trial in range(1, 4097):
            a = (1 << 90)+2*trial-1
            b = rounded_b(a, lower)
            assert b == rounded_b(a, upper)
            p = a*a+3*b*b
            if not fmpz(p).is_prime():
                continue
            # arctan is 1-Lipschitz and sqrt(3) < 2.
            err = max(abs(a*t-b*SCALE) for t in (lower, upper))
            assert 2*err*(1 << 70) < a*SCALE
            assert a % 2 and b % 4 == 0 and p % 24 == 1
            assert 2**80 < p < 2**184 and p not in primes
            primes.append(p)
            proposals.append(trial)
            break
        else:
            raise AssertionError(f"no directed prime for angle {j}")
        if j < 15:
            lo, hi = half_cos(lo, hi)
    alpha = (SCALE-hi)*ANGLE_SCALE//(2*SCALE)
    assert alpha == (SCALE-lo)*ANGLE_SCALE//(2*SCALE)
    assert alpha*2**30 < ANGLE_SCALE
    print("proposal indices", proposals)
    print("proposals, bits of P, alpha numerator", sum(proposals), prod(primes).bit_length(), alpha)


def lifted(x, y, b1, b2):
    a, b = 2*x, y
    for real, imag in ((7, b1), (17, b2)):
        a, b = real*a-3*imag*b, imag*a+real*b
    assert a % 4 == 2 and b % 2
    return abs(a)//2, abs(b)


def near_boundary(x, y):
    """Flag |sin(4 theta)| <= 1/8, including all uncertain source angles."""
    u, v = 4*x*x, 3*y*y
    return 1024*u*v*(u-v)**2 <= (u+v)**4


def small_grid():
    lo, hi = half_cos(0, 0)
    alpha = (SCALE-hi)*ANGLE_SCALE//(2*SCALE)
    assert alpha == (SCALE-lo)*ANGLE_SCALE//(2*SCALE)
    # Each toy angle differs from its exact value by less than 1/64.
    for a, b, bounds in ((7, 4, (0, 0)), (17, 4, (lo, hi))):
        for t in slope_bounds(*bounds):
            assert 2*abs(a*t-b*SCALE)*64 < a*SCALE
    factor = 97*337
    stats = Counter()
    for step in (192, 384):
        for anchor in range(7, step, 24):
            labels = [anchor+i*step for i in range(4)]
            top = factor*labels[-1]
            ycap = top*alpha//ANGLE_SCALE
            assert ycap < factor*step
            source = actual_points(labels)
            direct = actual_points([factor*n for n in labels])
            oracle = {(i, x, y) for i, x, y in direct
                      if 3*y*y*ANGLE_SCALE <= alpha*factor*labels[i]}
            left = {}
            for x in range(1, isqrt(top//4)+1, 2):
                u = 4*x*x
                i = -((factor*anchor-u)//(factor*step))
                if 0 <= i < len(labels) and u*ANGLE_SCALE >= (ANGLE_SCALE-alpha)*factor*labels[i]:
                    left.setdefault(u % (factor*step), []).append((i, x))
            read = set()
            for y in range(1, isqrt(ycap//3)+1, 2):
                for i, x in left.get((factor*anchor-3*y*y) % (factor*step), ()):
                    read.add((i, x, y))
            assert read == oracle
            for i, n in enumerate(labels):
                points = [(x, y) for j, x, y in source if j == i]
                lifted_direct = {(x, y) for j, x, y in direct if j == i}
                if gcd(n, factor) > 1:
                    stats["shared labels"] += 1
                    stats["shared count errors"] += len(lifted_direct) != 4*len(points)
                    continue
                expected = set()
                for x, y in points:
                    images = {lifted(x, y, b, c) for b, c in product((-4, 4), repeat=2)}
                    assert len(images) == 4 and not expected.intersection(images)
                    expected.update(images)
                    kept = sum((i, u, v) in read for u, v in images)
                    if near_boundary(x, y):
                        stats["uncertain sources"] += 1
                        stats["uncertain errors"] += kept != 1
                    else:
                        assert kept == 1
                        stats["safe sources"] += 1
                assert expected == lifted_direct
                stats["coprime labels"] += 1
                stats["coprime lifts"] += len(expected)
                selected = sum(j == i for j, _, _ in read)
                rectangular = sum(3*v*v <= ycap for _, v in lifted_direct)
                stats["flat cutoff bit errors"] += (rectangular-selected) % 2
    assert stats["flat cutoff bit errors"] and stats["safe sources"]
    print("angular controls", dict(stats))


if __name__ == "__main__":
    directed_grid()
    small_grid()
