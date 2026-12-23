"""Exact contributions along rational directions in one full-size 9,240-step window."""
from collections import Counter
from math import gcd, isqrt

from grid_circle_cube import POWER, Q, RESIDUE
from grid_circle_windows import LENGTH

E = (POWER+3)//2
CAP = 1 << 17
FIRST = 29**2
WIDTH = FIRST+Q*(LENGTH-1)
MAX_W = isqrt(WIDTH)


def directions(cap):
    """Primitive Pythagorean directions in the open first octant."""
    for m in range(2, isqrt(cap)+1):
        for n in range(1+(m % 2), m, 2):
            c = m*m+n*n
            if c > cap:
                break
            if gcd(m, n) != 1:
                continue
            a, b = sorted((m*m-n*n, 2*m*n), reverse=True)
            assert a*a+b*b == c*c and a > b > 0
            yield a, b, c


def radius_mod(exponent, modulus):
    return 34*pow(2, exponent, modulus) % modulus


def screen(exponent, rays, check=False):
    # No need to expand R = 34*2^exponent, even to compute window indices.
    assert exponent >= 80
    assert CAP*WIDTH < 2*(34 << 80)-1
    assert 2*CAP**2*MAX_W < 34 << 80
    assert (radius_mod(exponent, Q)**2+FIRST) % Q == RESIDUE
    seeds = [w for w in range(1, MAX_W+1) if (w*w-FIRST) % Q == 0]
    counts = Counter({w: 1 for w in seeds})  # Horizontal axis.
    hits = set()
    for a, b, c in rays:
        residue = -a*radius_mod(exponent, c)*pow(b, -1, c) % c
        for w in range(residue, MAX_W+1, c):
            if (w*w-FIRST) % Q == 0:
                counts[w] += 1
                hits.add((a, b, c, w))
        for w in range(c-residue, MAX_W+1, c):
            if (w*w-FIRST) % Q == 0:
                counts[w] += 1
                hits.add((a, b, c, -w))
    assert sum(counts.values()) == len(counts)+len(hits)
    if check:
        # Small radius only. Directly construct each point and verify its line and norm.
        radius = 34 << exponent
        seen = {(radius, w) for w in seeds}
        for a, b, c, w in hits:
            u, remainder = divmod(a*radius+b*w, c)
            v, second = divmod(b*radius-a*w, c)
            assert not remainder and not second and u > v > 0
            assert u*u+v*v == radius**2+w*w
            assert a*u+b*v == c*radius and b*u-a*v == c*w
            assert (u, v) not in seen
            seen.add((u, v))
    # Independent check on the coprime w: each small divisor gives exactly one ray.
    clean = [w for w in seeds if w % 17]
    divisors = Counter({w: 1 for w in clean})
    for c in range(5, CAP+1, 4):
        if c % 17 == 0:
            continue
        residue = -radius_mod(exponent, c)**2 % c
        for w in clean:
            if w*w % c == residue:
                divisors[w] += 1
    assert all(counts[w] == divisors[w] for w in clean)
    if exponent == E:
        assert (len(seeds), len(hits), sum(value % 2 for value in counts.values())) == (965, 2015, 444)
        assert len(clean) == 908 and sum(counts[w] == 1 for w in clean) == 224
        assert counts[29] == 2 and counts[139] == 4 and counts[169] == 1
        assert (radius_mod(E, 19_709)**2+FIRST) % 19_709 == 0
        assert (FIRST-17+radius_mod(E, Q)**2) % Q == 0
    print("Exponent, axis, further points, positions with odd count", exponent, len(seeds),
          len(hits), sum(n % 2 for n in counts.values()))
    print("Coprime starts, with axis alone", len(clean), sum(counts[w] == 1 for w in clean))
    print("Most represented indices (w, count)", counts.most_common(3))
    return counts


def small_angles():
    """Exhaustive check against all points in small shells, including the axis."""
    for radius in (2501, 6007, 13007):
        width = 81
        rays = list(directions(9))
        assert 2*9*9*isqrt(width) < radius
        expected = Counter()
        actual = Counter()
        for u in range(isqrt(radius*radius//2), radius+1):
            for v in range(isqrt(radius*radius-u*u)+1, isqrt(radius*radius+width-u*u)+1):
                if not 0 < v < u:
                    continue
                for a, b, c in [(1, 0, 1), *rays]:
                    if (b*u-a*v)**2 < 2*c*radius-1:
                        expected[u*u+v*v-radius*radius] += 1
        for w in range(1, isqrt(width)+1):
            actual[w*w] += 1
            for a, b, c in rays:
                for sign in (-1, 1):
                    if (a*radius+sign*b*w) % c == 0:
                        actual[w*w] += 1
        assert actual == expected
    print("Three small shells matched direct angular tests")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    assert 2*E == POWER+3
    assert 64*Q < 64*34**2*8 < 65*Q
    assert WIDTH > (32*4_000)**2
    small_angles()
    rays = list(directions(CAP))
    print("Number of directions including axis", len(rays)+1)
    screen(80, rays, check=True)
    screen(E, rays)
