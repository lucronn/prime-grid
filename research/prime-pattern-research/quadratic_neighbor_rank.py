"""Residue populations and binary incidence ranks on the two fixed quaternion norms."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import gcd, isqrt, prod
from time import process_time

from quadratic_neighbors import (
    left_triple, multiply, norm, primitive_total, right_triple, shell, star,
)
from smooth import row_rank
from structure import primes_through


def roots(m):
    # Squares modulo 2m of the branch 1 mod 4 are distinct.
    table = {i*i % (2*m): i for i in range(1, m, 4)}
    assert len(table) == m//4
    return table


def torus(m, disc):
    table = roots(m)
    values = []
    for b in range(0, m, 8):
        a = table[(1+disc*b*b) % (2*m)]
        assert a % 8 == 1
        values.append((a, 0, b, 0) if disc == -2 else (a, b, 0, 0))
    return values


def reduced(point, m):
    return tuple(a % m for a in point)


def populations():
    counts = Counter()
    for k in (3, 4):
        m = 1 << k
        hist = Counter(norm(p) % (2*m) for p in product(range(m), repeat=4)
                       if (p[0]+p[1]) % 2)
        assert hist == {n: m**3//2 for n in range(1, 2*m, 2)}
        counts["units"] += sum(hist.values())
    for k in range(3, 7):
        m = 1 << k
        size = m**3//2
        for disc, triple in ((-2, left_triple), (-1, right_triple)):
            group = torus(m, disc)
            assert len(group) == m//8
            assert {reduced(multiply(a, b), m) for a in group for b in group} == set(group)
            for n in range(1, 66, 2):
                values = Counter()
                primitive = Counter()
                for point in shell(n):
                    origin = point if disc == -2 else star(point)
                    images = [multiply(g, origin) for g in group]
                    orbit = {reduced(image, m) for image in images}
                    assert len(orbit) == len(group)
                    tag = reduced(triple(point), m)
                    for image in images:
                        other = image if disc == -2 else star(image)
                        assert reduced(triple(other), m) == tag
                        assert norm(other) % (2*m) == n % (2*m)
                        counts["orbit checks"] += 1
                    key = min(orbit)
                    values[key] += 1
                    if gcd(*triple(point)) == 1:
                        primitive[key] += 1
                assert sum(primitive.values()) == 4*primitive_total(n, disc)
                tau = sum(n % i == 0 for i in range(1, n+1))
                inflation = prod((1+Q(1, isqrt(p)))**2
                                 for p in primes_through(n) if n % p == 0)
                for hist, factor in ((values, 1), (primitive, inflation)):
                    # Sum over occupied orbits, with the full uniform term removed.
                    variance = Q(sum(v*v for v in hist.values()), len(group))
                    variance -= Q(sum(hist.values())**2, size)
                    assert 0 <= variance <= Q(4*tau*tau*n, len(group))*factor**2
                    counts["mean square checks"] += 1
    print("Residues", dict(counts))


def chart(point, m, disc):
    if disc == -2:
        u, v, w = left_triple(point)
        return u*pow(w, -1, m) % m, (v//2)*pow(w, -1, m) % m
    e, b, d = right_triple(point)
    return b*pow(e, -1, m) % m, d*pow(e, -1, m) % m


def charts():
    counts = Counter()
    for k in range(3, 10):
        m = 1 << k
        table = roots(m)
        left, right = {}, {}
        for i, j in product(range(0, m, 8), repeat=2):
            b, d = 2+i, j
            a = table[(-1-b*b-2-2*d*d) % (2*m)]
            p = a, b, 1, d
            u, v = chart(p, m, -2)
            assert u % 8 == v % 8 == 6
            left[u, v] = p
            e, f = i, 2+j
            x = table[(1-2*(e*e+f*f)) % (2*m)]
            q = x, 0, e, f
            xi, eta = chart(q, m, -1)
            assert xi % 8 == 0 and eta % 8 == 2
            right[xi, eta] = q
        assert len(left) == len(right) == (m//8)**2
        counts["chart coordinates"] += len(left)+len(right)
        # Every parameter is used on both sides, with two different pairings.
        columns = sorted(right.items())
        for offset in (0, len(columns)//3):
            for index, ((u, v), p) in enumerate(sorted(left.items())):
                (xi, eta), q = columns[(index+offset) % len(columns)]
                w = multiply(p, q)
                a, b = u//8, v//8
                x, y = xi//8, eta//8
                assert (right_triple(w)[2] % m == 0) == (
                    (1+a+y+12*x+16*b*x) % (m//8) == 0)
                counts["paired determinants"] += 1
    print("Charts", dict(counts))


def incidence_rows(length, multiplier):
    for slope, offset in product(range(length), repeat=2):
        yield sum(1 << (length*x+(offset+multiplier*slope*x) % length)
                  for x in range(length))


def ranks():
    for multiplier in (1, 2, 16):
        actual = []
        for k in range(7):
            length = 1 << k
            rank = row_rank(incidence_rows(length, multiplier))
            pivot = predicted = 0
            for j in range(length):
                pivot += multiplier*(j & -j)
                predicted += max(0, length-pivot)
            assert rank == predicted
            actual.append(rank)
        print("Multiplier, binary ranks through 64", multiplier, actual)


def target():
    k = 38_000_000
    bits = 83_048_210
    omega = (bits+1)//25
    assert Q(omega, 2**25) < Q(1, 10)
    # log(2)>0.693 and sqrt(B)>5792. Work entirely with small rational bounds.
    log_cost = Q(2*omega*1000, 5792*693)
    assert log_cost < 1656
    missing = 2*k-Q(23*bits, 25)+2*log_cost+1
    assert missing < -401_040
    per_orbit = 2*k-Q(23*bits, 50)+log_cost+2
    assert per_orbit-2*(k-19_000_000) < -200_000
    assert 16*(1+Q(k-3, 2)) < 2**29
    # At least N/2^30 pivots of size >N/2, before deleting unoccupied rows.
    assert 2*(k-3)-32 == 75_999_962
    print("Log2 error inflation, missing fraction cap, rank exponent",
          float(log_cost), float(missing), 2*(k-3)-32)


if __name__ == "__main__":
    for check in (populations, charts, ranks, target):
        start = process_time()
        check()
        print(check.__name__, "CPU", process_time()-start)

