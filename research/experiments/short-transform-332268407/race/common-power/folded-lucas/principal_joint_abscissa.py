"""Exact height, denominator and discrete projection checks for the Proth list."""
from collections import defaultdict
from fractions import Fraction
from math import factorial, gcd, isqrt, prod

from flint import fmpz

from principal_orientation import norm_pair


def thresholds():
    m, k, h, c = 332_192_807, 3*(1 << 26)-1, 221_461_870, 55_365_452
    assert k < 1 << 28 and m+28 < 2*(h-c)
    lift = min(m, 2*(m-h-1))
    assert lift == h+2 and min(m, 2*(m-(h+1)-1)) < h+3
    exceptions = [2*j*j for j in range(1, isqrt(k//2)+1) if j % 3]
    assert len(exceptions) == 6689 and all(v % 3 == 2 and v <= k for v in exceptions)
    print("H, lift, denominator bits, square exceptions", h, lift, c, len(exceptions))

    # Universal rotations. All large bounds are tested on exponents alone.
    assert 2*11**2 < 2**8 and 2*27_682_722+8 == c
    weight = Fraction(5,18)+sum(Fraction(4,d) for d in range(34,52))
    assert weight < 2
    # exp(9/4) < 10 by the ordinary Taylor series with geometric tail.
    x = Fraction(9,4)
    assert sum(x**j/factorial(j) for j in range(9))+x**9/factorial(9)/(1-x/10) < 10
    assert Fraction(2**8, factorial(8)) < Fraction(1,150)
    # At order <=7 at most 8*2^(52*7) intersections, period <=2^(52*7).
    assert 3+52*7+2+52*7-27_682_721 < -90
    count = 4_798_529*((m+28)//34)
    assert count < 48*10**12 and Fraction(2*count,2**52) < Fraction(1,45)
    assert 47+1-27_682_721 < -90
    # Odd primes larger than 2^52 dividing both parameters.
    assert Fraction(4,2**52) < Fraction(1,2**48)
    fraction = Fraction(1,10)-Fraction(1,150)-Fraction(1,45)-Fraction(1,2**46)
    assert fraction > Fraction(1,15)
    assert 11**2 > 15*8 and 2*27_682_721+3 == 55_365_445
    print("local weight upper, universal fraction lower", float(weight), float(fraction))


def multiply(z, w):
    a,b = z
    c,d = w
    return a*c-b*d, a*d+b*c


def points(n):
    """All positive odd-first points at odd norm n, or all positive ordered points at even n."""
    if n % 4 == 0:
        raise ValueError("only odd n or n = 2 mod 4 used")
    results = {(1,0)}
    for p, e in fmpz(n).factor():
        p, e = int(p), int(e)
        if p % 4 == 3:
            if e % 2:
                return set()
            factor = p**(e//2)
            results = {(x*factor,y*factor) for x,y in results}
        else:
            a,b = (1,1) if p == 2 else norm_pair(p,1)
            for _ in range(e):
                results = {multiply(z,(a,s*b)) for z in results for s in (1,-1)}
    out = {(abs(x),abs(y)) for z in results for x,y in (z,z[::-1])
           if x % 2 and y}
    assert all(x*x+y*y == n for x,y in out)
    return out


def ordered(n):
    """Both orders of nonzero coordinates at nonsquare n."""
    solutions = points(n)
    return solutions | {(y,x) for x,y in solutions}


def discrete():
    for n in range(2, 10000):
        if n % 4 == 0 or isqrt(n)**2 == n:
            continue
        direct = set()
        for x in range(1, isqrt(n)+1):
            y = isqrt(n-x*x)
            if y*y == n-x*x:
                direct.add((x,y))
        assert ordered(n) == direct
    norms = {1,2,5,13,17,25,37,41,65,85,169,289,625,841,1681}
    checked = rational = projected = collisions = 0
    for m in (53,59,61,65):
        peak = 128
        h = (2*m-4)//3
        assert min(m,2*(m-h-1)) >= h+2
        labels = {k:1+(k << m) for k in range(2,peak+1,3)}
        all_points = {k:points(n) for k,n in labels.items()}
        directions = {(1,0,1),(0,1,1)}
        for u in range(1,17):
            for v in range(1,17):
                c = u*u+v*v
                if gcd(u,v) > 1 or c%2 == 0 or c*c*max(labels.values()) >= 1 << (2*h):
                    continue
                directions.add((u*u-v*v,2*u*v,c))
        seen = set()
        for k, group in all_points.items():
            if isqrt(2*k)**2 == 2*k:
                continue
            # Rotate by both signs, including imprimitive input points.
            for a,b,c in directions:
                if gcd(c,labels[k]) > 1:
                    continue
                for x,y in group:
                    for sign in (-1,1):
                        value = Fraction(sign*(a*x-b*y),c)
                        assert value not in seen
                        seen.add(value)
                        projected += 1
        for d in sorted(norms):
            if d*max(labels.values()) >= 1 << (2*h):
                continue
            support = defaultdict(set)
            for k,n in labels.items():
                assert isqrt(d*n)**2 != d*n
                group = ordered(d*n)
                checked += 1
                for x,y in group:
                    support[x].add(k)
                    if isqrt(d)**2 == d:
                        rational += 1
            repeats = {x for x, ks in support.items() if len(ks)>1}
            assert len(repeats) <= 1
            for x in repeats:
                collisions += 1
                assert d % 8 == 1 and (x*x-d) % (1 << (h+2)) == 0
                if isqrt(d)**2 == d:
                    assert x*x == d
                    assert support[x] == {k for k in labels if isqrt(2*k)**2 == 2*k}
    # Outside the height bound even nonspecial labels can share a projection.
    assert 25**2+4**2 == 1+(5 << 7) and 25**2+28**2 == 1+(11 << 7)
    print("norms, rational points, rotated abscissas, repeated bins", checked,
          rational, projected, collisions)


if __name__ == "__main__":
    thresholds()
    discrete()
