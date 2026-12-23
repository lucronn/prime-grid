"""Hecke images, compressed ordinary sections and refined-grid scalar controls."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, isqrt

from prime_norm_half_fiber import euler7
from prime_norm_half_jump import rank
from prime_norm_half_lottery_window import quotient, window
from primitive import divide, divisors
from structure import primes_through


def unary(n):
    return gcd(n, 6) == 1 and isqrt(n)**2 == n


def norm_table(limit):
    table = bytearray(limit+1)
    for x in range(1, isqrt(limit//4)+1):
        for y in range(1, isqrt((limit-4*x*x)//3)+1):
            value = 4*x*x+3*y*y
            if value % 24 == 7:
                table[value] ^= 1
    assert list(table[7::24]) == euler7((limit-7)//24)
    return table


def hecke(table):
    for indices, labels in ((range(1, 122), range(1, 241)),
                            (range(122, 344), range(241, 361))):
        stats = Counter()
        for n in indices:
            if gcd(n, 6) != 1:
                continue
            for j in labels:
                actual = sum(table[n*j//(d*d)] for d in divisors(gcd(n, j))) % 2
                expected = unary(n)*table[j] ^ table[n]*unary(j)
                assert actual == expected
                stats["comparisons"] += 1
                stats["marks"] += actual
                stats["dilation mistakes"] += actual != table[n*j]
        assert stats["marks"] and stats["dilation mistakes"]
        print("Hecke", dict(stats))


def common_prime(table):
    stats = Counter()
    for p in (5, 7, 11, 31):
        for stride in (24, 24*p):
            for start in range(1, stride):
                if p*start % 24 != 7:
                    continue
                length = min(40, (len(table)-1-p*start)//(p*stride)+1)
                values = [table[p*(start+j*stride)] for j in range(length)]
                direct = [int(p % 24 == 7 and unary(start+j*stride)) for j in range(length)]
                stats["unary"] += sum(direct)
                if stride % p:
                    offset = -start*pow(stride, -1, p) % p
                    initial = (start+stride*offset)//p
                    for j in range(offset, length, p):
                        direct[j] ^= table[initial+stride*((j-offset)//p)]
                elif start % p == 0:
                    for j in range(length):
                        direct[j] ^= table[start//p+j*(stride//p)]
                assert direct == values
                stats["terms"] += length
                # Moving the start by one step leaves a predecessor in the raw section.
                stats["lost predecessors"] += values[0]
                for cut in range(1, length):
                    assert sum(values[1:cut+1]) % 2 == (sum(direct[:cut+1]) ^ values[0]) % 2
                    stats["cuts"] += 1
    assert stats["lost predecessors"] and stats["unary"]
    print("common prime", dict(stats))


def stretch(word, step):
    return sum(1 << (i*step) for i in range(word.bit_length()) if word >> i & 1)


def masks():
    modulus = 0x20820CD24A0C145433
    for seed in (1, 3, 65, 2**23+33):
        numerator, denominator = quotient(seed, modulus)
        expected = 46 if seed == 2**23+33 else 69
        orders = []
        for step in (1, 2, 3, 4, 7, 14, 47):
            a, b = stretch(denominator, step), stretch(numerator, step)
            while b:
                a, b = b, divide(a, b)[1]
            degree = 69*step-(a.bit_length()-1)
            assert degree == expected*step
            orders.append(degree)
            if step <= 7:
                word = stretch(window(seed, modulus, 138), step)
                width = 69*step
                mask = (1 << width)-1
                assert rank((word >> i) & mask for i in range(width)) == degree
        print("orders", seed, orders)


def refined_grid():
    m, start, anchors = 480, 127, 16
    primes = set(primes_through(40_000))
    stats = Counter()
    for step in (2, 3, 5, 7):
        for rho in range(step):
            if m*rho % step or (m*rho//step) % 120:
                continue
            slopes = [delta//step for delta in range(5, 22) if delta % step == rho]
            assert slopes == list(range(slopes[0], slopes[-1]+1))
            offset = m*rho//step
            stats["classes"] += 1
            for i, j in combinations(range(3*step+1), 2):
                direct = 0
                for a, slope in product(range(anchors), slopes):
                    stride = offset+m*slope
                    left = start+m*a+i*stride
                    right = start+m*a+j*stride
                    assert right < 40_000 and gcd(left*right, m) == 1
                    direct += left in primes and right in primes
                frozen = 0
                for z in range(i*slopes[0], anchors+i*slopes[-1]):
                    left = start+i*offset+m*z
                    if left not in primes:
                        continue
                    eligible = [s for s in slopes if 0 <= z-i*s < anchors]
                    if eligible:
                        assert len(eligible) == eligible[-1]-eligible[0]+1
                    frozen += sum(left+(j-i)*(offset+m*s) in primes for s in eligible)
                assert direct == frozen
                stats["pairs"] += 1
                stats["prime pairs"] += direct
    print("refined grid", dict(stats))


def blank_branch():
    target = 0b1010101
    for marks, probes in product(range(128), repeat=2):
        union = (marks & (target | probes)).bit_count()
        unseen = (marks & target & ~probes).bit_count()
        blank = not marks & probes
        odd = (marks & target).bit_count() % 2
        assert int(blank and odd) >= unseen*(2-union)
        assert int(blank and not odd) >= 1-union
    scale = 2**21
    u, v = F(".2811038975")/scale, F(".2811039304")/scale
    pair = F(".0790194197")/scale**2*(1+F(1, 2**25))**6
    false = F(".0000000084")/scale
    budget = 3_200_000
    bounds = []
    for h, overlap in product((3_701_601, 4_198_400), (0, budget)):
        size = h+budget-overlap
        odd = (h-overlap)*(u-(size-1)*pair)-size*false
        even = 1-size*(v+false)
        bounds.append(min(odd, even))
        print("h, overlap, odd, even", h, overlap, float(odd), float(even))
    assert min(bounds) > F(".004")


if __name__ == "__main__":
    ordinary = norm_table(343*360)
    hecke(ordinary)
    common_prime(ordinary)
    masks()
    refined_grid()
    blank_branch()
