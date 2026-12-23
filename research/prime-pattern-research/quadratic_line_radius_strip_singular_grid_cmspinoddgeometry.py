"""Short checks of the parameter map, tangent lattice and representation bound."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, isqrt


def norm(v):
    a, b, c, d = v
    return a*a+5*b*b+2*c*c+10*d*d


def real(v):
    a, b, c, d = v
    return a*c+5*b*d


def direct(lo, hi):
    solutions = set()
    for y in range(lo, hi+1, 2):
        radius = isqrt(2*y*y)
        for x in range(1, radius+1, 2):
            n = 2*y*y-x*x
            for w in range(1, isqrt(n//5)+1, 2):
                z = isqrt((n-5*w*w)//2)
                if 2*z*z+5*w*w == n:
                    for i, j, k in product((-1, 1), repeat=3):
                        solutions.add((i*x, y, j*z, k*w))
    return solutions


def reconstruct(lo, hi):
    bound = isqrt(4*hi)
    odds = range(-bound+(bound+1) % 2, bound+1, 2)
    coords = range(-bound, bound+1)
    oriented = Counter()
    for a, b in product(odds, repeat=2):
        u = a*a+5*b*b
        if u > 4*hi:
            continue
        for c, d in product(coords, repeat=2):
            v = 2*c*c+10*d*d
            if (u+v) % 8 or u+v > 4*hi:
                continue
            x, y, z, w = a*c+5*b*d, (u+v)//4, (v-u)//4, b*c-a*d
            if gcd(x, y, z, w) != 1:
                continue
            assert x % 2 and z % 2 and w % 2
            for m in range(1, hi//y+1, 2):
                if m*y >= lo:
                    oriented[m*x, m*y, m*z, m*w] += 1
    actual = direct(lo, hi)
    assert oriented.keys() <= actual
    assert all(oriented[x, y, z, w]+oriented[x, y, -z, -w] == 2
               for x, y, z, w in actual)
    normalized = sum(z % 4 == w % 4 == 1 for _, _, z, w in actual)
    assert 4*normalized == len(actual)
    print("Centers, signed, normalized, missed without swap",
          lo, hi, len(actual), normalized, len(actual-oriented.keys()))


def tangent():
    low = [v for v in product(range(4), repeat=4)
           if v[0] % 2 and v[1] % 2 and norm(v) % 8 == 0 and real(v) % 4 == 1]
    for size in (4, 8, 16, 32):
        assert len(low) == size*size
        bucket = Counter()
        lifted = []
        for r in low:
            a, b, c, d = r
            gradient = c, 5*d, a, 5*b
            for lam in range(1, size):
                s = gcd(lam, size)
                q = size//s
                eta = tuple((lam//s*t+q//2) % q-q//2 for t in gradient)
                i, j, k, l = eta
                assert (10*i*i+2*j*j+5*k*k+l*l) % q == 0
                assert (5*i*k+j*l-5*(lam//s)**2) % q == 0
                bucket[s, eta] += 1
            if size < 32:
                for step in product((0, size), repeat=4):
                    v = tuple(x+y for x, y in zip(r, step))
                    if norm(v) % (4*size) == 0 and real(v) % (2*size) == 1:
                        lifted.append(v)
        assert all(n <= 4*s*s for (s, _), n in bucket.items())
        print("Dyadic modulus, low classes, dual pairs", size, len(low), sum(bucket.values()))
        low = lifted


def odd():
    for p in (3, 5, 7, 11, 13):
        values = Counter(norm(v) % p for v in product(range(p), repeat=4))
        target = 6*p*p if p == 5 else p**3-p
        assert all(values[t] == target for t in range(1, p))
        print("Odd prime, count per nonzero class", p, target)


def margins():
    k, h, u, v, large, width = 166490646, 55745323, 108648096, 54999925, 20000000, 15000000
    bound = 2*k+3
    assert bound < 2**29 and bound+20*(29*1024+2**20) < 20*18000000
    assert 18000000+3-large < -1000000 and 2*18000000+2-v < -1000000
    assert width+(k+large)//2-u == -402773
    assert 2*h+5 < 2**27-1 and 2*4*5*18**2 < 2**14
    assert 95+h-4*width == -4254582
    signed = 6*Fraction(6, 5)*81*45*2*Fraction(1001, 1000)
    assert signed+1 < 2**16 and (signed+1)/4 < 2**14
    print("Signed upper before content tail", float(signed))


if __name__ == "__main__":
    reconstruct(2, 24)
    reconstruct(26, 64)
    tangent()
    odd()
    margins()
