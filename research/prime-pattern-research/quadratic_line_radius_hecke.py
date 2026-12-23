"""Small odd-level Hecke checks on the untwisted radius coefficient."""

from collections import Counter
from functools import cache
from math import gcd, isqrt


@cache
def theta9(limit):
    values = bytearray(limit+1)
    for y in range(1, isqrt(limit//8)+1, 2):
        for x in range(1, isqrt(limit-8*y*y)+1, 2):
            values[x*x+8*y*y] ^= 1
    return values


def radii(limit, scale, coefficients):
    values = bytearray(limit+1)
    for t in range(1, isqrt(limit//scale)+1, 2):
        shift = scale*t*t
        for i in range(limit-shift+1):
            values[i+shift] ^= coefficients[i]
    return values


def points(a, u):
    x = 2**a
    answer = []
    for t in range(1, isqrt((x-1)**2//x)//u+1, 2):
        n = (x-1)**2-x*(u*t)**2
        for j in range(1, isqrt(n//8)+1, 2):
            i = isqrt(n-8*j*j)
            if i % 2 and i*i+8*j*j == n:
                answer.append((i, j, t))
    return answer


@cache
def odd_divisors(m):
    return [d for d in range(1, m+1, 2) if m % d == 0]


def hecke(data, m, level, stop):
    out = bytearray(stop+1)
    assert m*stop < len(data)
    for d in odd_divisors(m):
        if gcd(d, level) == 1:
            for n in range(d, stop+1, d):
                out[n] ^= data[m*n//(d*d)]
    return out


def square_tests():
    stats = Counter()
    for a in (5, 7, 9):
        x, index = 2**a, 2**a-1
        for u in range(1, isqrt((index**2-9)//x)+1, 2):
            start = 9+x*u*u
            data = radii(index**2, x*u*u, theta9(index**2))
            assert data.index(1) == start and not any(data[::2])
            answer = len(points(a, u)) % 2
            assert data[-1] == answer
            first = hecke(data, index, u*u, index)
            assert not any(first[:(start+index-1)//index])
            twice = hecke(first, index, u*u, 1)[1]
            proper = [index**2//(d*d) for d in odd_divisors(index)[1:] if gcd(d, u) == 1]
            assert twice == (answer+sum(data[k] for k in proper)) % 2
            if all(k < start for k in proper):
                assert twice == answer
                stats["gap cases"] += 1
            if gcd(u, index) != 1:
                stats["common factors"] += 1
                assert all(gcd(u, index)**2 <= index**2-x*(u*t)**2
                           for t in range(1, isqrt(index**2//x)//u+1, 2))
            if a == 9:
                middle = hecke(data, 7, u*u, index**2//7)
                assert hecke(middle, 73, u*u, index) == first
                stats["coprime compositions"] += 1
            stats["words"] += 1
            stats["nonzero words"] += answer
    m = 5*31
    data = radii(m*m, 32*9, theta9(m*m))
    twice = hecke(hecke(data, m, 9, m), m, 9, 1)[1]
    assert data[31**2] == 1 and twice != data[-1]
    print("Square-index tests", dict(stats))


def lowering():
    limit = 65_535
    f = theta9(limit)
    for p in (3, 5, 7, 11):
        high = radii(limit, 32*p*p, f)
        lowered = high[::p*p]
        other = radii(limit//(p*p), 32, f[::p*p])
        assert lowered == other
        same = f[::p*p] == f[:len(lowered)]
        if p in (5, 7):
            assert same
        if p == 3:
            assert not same
        print("Prime, prefix size, unchanged first factor", p, len(lowered), same)
    for a, p in ((5, 3), (7, 5)):
        center = (2**a-1)**2
        high, low = points(a, p), points(a, 1)
        assert len(high) % 2 != len(low) % 2
        assert center % p and radii(center, 2**a*p*p, theta9(center))[-1] == len(high) % 2
        print("Height, extra prime, original and lowered points", a, p, high, low)


if __name__ == "__main__":
    assert 67*751*3301 == 166_096_417
    assert 66*750*3300 == 163_350_000
    square_tests()
    lowering()
