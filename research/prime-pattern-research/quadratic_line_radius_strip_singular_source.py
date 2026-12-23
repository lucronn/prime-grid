"""Bound and directly check the square correction on a singular row."""

from collections import Counter
from fractions import Fraction as F
from math import gcd, isqrt

from quadratic_line_radius_strip_anchored import marker, square
from quadratic_line_radius_strip_cofactor import progression
from quadratic_line_radius_strip_cubic_proof import log_bounds
from structure import primes_through


def bounds():
    a, p, e = 69_863_443, 51_200_101, 2_161_856
    b0 = (a+1)//2
    l2, h2 = log_bounds(F(2))
    l3, h3 = log_bounds(F(3))
    lp, hp = log_bounds(F(p, 2**25))
    lo, hi = 25+lp/h2, 25+hp/l2
    tlo = (3*a-1)*l3/(2*h2)-e*hi
    thi = (3*a-1)*h3/(2*l2)-e*lo
    b = b0
    while (2*b+1)*l3/h2 <= thi-lo/2:
        b += 1
    assert (2*b-1)*h3/l2 < tlo-hi/2
    assert 2*thi < 221_465_000
    assert thi-lo/2-(2*b0+1)*l3/h2 < 1091
    small = len(primes_through(256))
    bad = 1092+28*small+F(221_465_000, 8)
    assert bad < 27_686_000
    for j in (b0, b):
        # The chosen CRT period includes 7 in P. The width is .04 T.
        period = 24_286_730+j*h3/l2
        supply = tlo-6-period
        retained = (3*a-1)*l3/(2*h2)-j*h3/l2-10
        assert bad-supply < -3_300_000
        print("b, CRT offset bits, retained bits, bad-fraction exponent upper",
              j, int(supply), int(retained), -int(supply-bad))
    print("First sufficient exponent, excess digits", b, b-b0)


def raw(p, H, base, solutions, stats):
    A = p*p*base
    for cutoff in (0, A//2):
        top = isqrt((A-1-cutoff)//3)
        first = second = screened = 0
        for u in range(H, top+1, 2*H):
            n = A-3*u*u
            bit = marker(n)
            first ^= bit
            if u % p:
                screened ^= bit
            else:
                second ^= marker(n//(p*p))
            stats["labels"] += 1
        correction = sum(p**3*z*z > cutoff for w, z in solutions) % 2
        assert screened == first ^ second ^ correction
        stats["scale comparisons"] += 1


def controls():
    stats = Counter()
    failure = None
    for p in (13, 37, 61):
        for b in range(1, 4):
            H = 7*3**b
            M = 3**(2*b+1)
            for y in range(1, 302, 2):
                if gcd(y, 3*p) != 1:
                    continue
                for s in range(1, 20, 2):
                    v = H*s
                    if v % p == 0:
                        continue
                    base = p*y*y+3*v*v
                    top = isqrt((base-1)//3)
                    pairs = set()
                    for w in range(H, top+1, 2*H):
                        r = base-3*w*w
                        if r % p == 0 and square(r//p):
                            pairs.add((w, isqrt(r//p)))
                    zmax = isqrt((base-1)//p)
                    lifted = set()
                    for sign in (1, -1):
                        for z in progression(1, zmax+1, sign*y, 2*M):
                            w2, rem = divmod(base-p*z*z, 3)
                            w = isqrt(w2)
                            if not rem and w*w == w2 and w % (2*H) == H:
                                lifted.add((w, z))
                    assert pairs == lifted and (v, y) in pairs
                    if zmax < M:
                        assert pairs == {(v, y)}
                        stats["forced"] += 1
                    if len(pairs) > 1:
                        stats["multiple"] += 1
                        if failure is None:
                            failure = p, b, v, y, sorted(pairs)
                            raw(p, H, base, pairs, stats)
                    if y in (1, 5) and s == 1:
                        raw(p, H, base, pairs, stats)
                    stats["centers"] += 1
    print("Tiny checks", dict(stats), "first multiple", failure)


if __name__ == "__main__":
    bounds()
    controls()
