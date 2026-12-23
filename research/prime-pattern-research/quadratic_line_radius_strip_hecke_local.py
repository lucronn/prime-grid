"""Local Hecke actions, translated identities and rational-mask projection."""

from collections import Counter
from functools import cache
from math import gcd, isqrt

from quadratic_line_radius_euler_sources import pentagonal_power
from quadratic_line_radius_strip_octant import population
from quadratic_line_radius_strip_ternary_line import positive
from quadratic_line_radius_strip_triangles import unary


def square(n):
    return n >= 0 and isqrt(n)**2 == n


def exceptional(n, p):
    return n % p == 0 and square(n//p)


def local(stats):
    for p in (5, 7, 13, 37):
        for n in range(13, 6145, 24):
            above = positive(n*p*p, 4) % 2
            middle = positive(n, 4) % 2
            below = positive(n//(p*p), 4) % 2 if n % (p*p) == 0 else 0
            assert above ^ middle == exceptional(n, p)
            assert above ^ (middle if n % p else 0) ^ below == 0
            stats["coefficients"] += 1
            stats["exceptions"] += above != middle
            stats["square divisors"] += n % (p*p) == 0
            stats["lower repairs"] += below
    assert stats["exceptions"] and stats["lower repairs"]


def translated(stats):
    limit = (37**2*(24*127+16)-13)//24
    words = pentagonal_power(13, limit).to_bytes(limit//8+1, "little")

    def marker(n):
        assert n % 24 == 13
        pos = (n-13)//24
        return (words[pos//8] >> (pos % 8)) & 1

    for p in (5, 7, 13, 37):
        for j in range(128):
            base = 24*j+16
            large = p*p*base
            primitive = content = correction = 0
            for u in range(1, isqrt(large//3)+1, 2):
                n = large-3*u*u
                if u % p:
                    primitive ^= marker(n)
                else:
                    content ^= marker(n)
                    correction ^= exceptional(n//(p*p), p)
            assert primitive ^ content == unary(j) == unary((large-16)//24)
            assert primitive == correction
            stats["translations"] += 1
            stats["primitive ones"] += primitive
            if p % 24 != 13:
                assert primitive == 0
    assert stats["primitive ones"]


def incidence(total, scale, labels):
    result = 0
    for index, n in enumerate(labels):
        delta = total-scale*scale*n
        if delta % 3 == 0 and delta % 2 and square(delta//3):
            result |= 1 << index
    return result


def projection(a, wheel, stats):
    _, _, population_labels = population(a, wheel)
    labels = [n for n in population_labels if gcd(n, 5*7*13) == 1]
    stats["rough labels"] += len(labels)
    scales = (1, 5, 7, 13, 25, 35)
    targets = {d*d*n+3*u*u for n in labels for d in scales
               for u in (1, 3, 5, 7, 9, 13, 25, 35)}

    @cache
    def row(total, h):
        return incidence(total, h, labels)

    for total in targets:
        for d in scales:
            c = gcd(total, d*d)
            z = isqrt(c)
            direct = incidence(total, d, labels)
            reduced = 0
            if z*z == c:
                h = d//z
                assert gcd(total//c, h) == 1
                reduced = row(total//c, h)
                stats["singular reductions"] += z > 1 and direct != 0
                stats["nonintegral centers"] += h > 1 and direct != 0
            assert direct == reduced
            stats["projected masks"] += 1


def crossed(stats):
    for W in (3, 5, 7, 15, 21):
        for h, r in ((5, 7), (7, 5), (13, 35), (25, 13)):
            for v in range(1, 22, 2):
                if gcd(h, v) != 1:
                    continue
                g = gcd(v, W)
                for k in (1, 2, 3):
                    other = v+2*h*h*W*W*k//g
                    B = k*(v//g)+k*k*(h*W//g)**2
                    assert B % 2 == 0 and gcd(other, W) == g
                    gap = 12*W*W*B
                    n = 2*gap+13
                    u = r*r*W*W*B-1
                    A, C = h*h*n+3*v*v, r*r*n+3*u*u
                    assert A == h*h*(n-gap)+3*other*other
                    assert C == r*r*(n-gap)+3*(u+2)**2
                    assert gcd(A, h) == gcd(C, r) == 1
                    diff = A*r*r-C*h*h
                    assert diff and gap % (24*W*W) == 0
                    for x, y in ((v, u), (other, u+2)):
                        assert diff == 3*(r*x-h*y)*(r*x+h*y)
                        assert gcd(r*x, W) <= r*g
                        stats["additional gcd"] += gcd(r*x, W) > g
                    stats["crossed pairs"] += 1
                    for p in (5, 7, 11, 13):
                        if W % p == 0:
                            continue
                        roots = sum((n-12*W*W*((v//g)*j+(h*W//g)**2*j*j)) % p == 0
                                    for j in range(p))
                        assert roots <= 2
                        if h % p == 0:
                            assert roots == 1
                            stats["linear sieves"] += 1
    assert stats["additional gcd"] and stats["linear sieves"]


if __name__ == "__main__":
    totals = Counter()
    local(totals)
    translated(totals)
    projection(5, 7, totals)
    projection(7, 35, totals)
    crossed(totals)
    print("Local identities", dict(totals))
