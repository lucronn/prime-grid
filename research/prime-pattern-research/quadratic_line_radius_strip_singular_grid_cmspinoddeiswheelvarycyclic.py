"""Binary cyclotomic traces, Laurent-to-polynomial checks and a directed reprice."""

from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction
from functools import cache
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlyvary import (
    D_BITS, K, SCALE, per_slot, schedule, wheels,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalpull import (
    indices, multiply, positive_pairs, unit_inverse,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalslope import prime
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryhecke import divisors, euler, q_power
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarylaurent import power
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarymoment import clips
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryrough import ordinary


def divide(numerator, denominator):
    quotient = 0
    while numerator.bit_length() >= denominator.bit_length():
        difference = numerator.bit_length()-denominator.bit_length()
        quotient ^= 1 << difference
        numerator ^= denominator << difference
    return quotient, numerator


@cache
def cyclotomic(b):
    word = (1 << b) ^ 1
    for d in divisors(b)[:-1]:
        word, rem = divide(word, cyclotomic(d))
        assert not rem
    return word


@cache
def root_sum(b, common, exponent):
    # A primitive b-th root is a zero of Phi_b, which can be reducible.
    word = 0
    for r in range(b):
        if gcd(common, r) == 1:
            word ^= 1 << (r*exponent % b)
    _, rem = divide(word, cyclotomic(b))
    assert rem in (0, 1)
    return rem


@cache
def reciprocal(m, limit):
    return power(unit_inverse(euler(limit), limit), m, limit)


def tate(n, m, last):
    # Return indices -m*n+24*i through last, before multiplying by X^h.
    all_terms = cyclic = 0
    for b in divisors(n):
        a = n//b
        cap = (m+last*b//a)//24
        if cap < 0:
            continue
        common = gcd(a, b)
        for i in indices(reciprocal(m, cap)):
            exponent = 24*i-m
            if (exponent*a) % b:
                continue
            energy = exponent*a//b
            assert (energy+m*n) % 24 == 0
            mark = 1 << ((energy+m*n)//24)
            if root_sum(b, 1, exponent % b):
                all_terms ^= mark
            if root_sum(b, common, exponent % b):
                cyclic ^= mark
    return all_terms, cyclic


def coefficient(word, m, n, h, positive):
    return sum((positive >> ((m*n-24*i)//24)) & 1
               for i in indices(word) if m*n-24*i >= h) % 2


def square_correction(n):
    return sum(ordinary(n//(d*d)) for d in range(1, isqrt(n)+1)
               if n % (d*d) == 0 and all(d % (p*p) for p in range(2, isqrt(d)+1))) % 2


def primitive(n):
    return sum(gcd(x, y) == 1 for x, y in positive_pairs(n, 1, 6)) % 2


def controls():
    stats = Counter()
    ceiling = 7+24*95
    for h, m in ((7, 1), (31, 25), (103, 49), (391, 145)):
        positive = q_power(h, m*ceiling//24)
        for n in range(7, ceiling+1, 24):
            full, cyc = tate(n, m, -1)
            old = coefficient(full, m, n, h, positive)
            new = coefficient(cyc, m, n, h, positive)
            raw = sum((positive >> ((m-24*i)*n//24)) & 1
                      for i in indices(reciprocal(m, m//24))) % 2
            assert old == ordinary(n)
            assert new == primitive(n) == square_correction(n)
            assert new == (prime(n) or n == 343), (n, new)
            stats["tests"] += 1
            stats["prime"] += prime(n)
            stats["higher power"] += n == 343
            stats["all vs cyclic"] += old ^ new
            stats["canonical vs cyclic"] += raw ^ new
    print("Cyclotomic", dict(stats))
    visits = Counter()
    for period in (16, 32, 64):
        for h, block, kept in clips(period):
            for t in kept:
                n = h*h-2*t*t
                value = square_correction(n)
                assert value == primitive(n)
                visits["norms"] += 1
                visits["prime"] += prime(n)
                visits["ordinary false"] += ordinary(n) and not prime(n)
                visits["cyclic false"] += value and not prime(n)
    print("Clips", dict(visits))


def recover(n, m, last):
    _, word = tate(n, m, last)
    coeffs = []
    # Subtract one full Laurent column per negative pivot.
    while word:
        i = (word & -word).bit_length()-1
        k = m*n-24*i
        assert k > 0, (n, m, k)
        coeffs.append(k)
        word ^= reciprocal(k, (last+k)//24) << i
    assert min(coeffs) >= m
    return coeffs


def low_jet():
    stats = Counter()
    for n in range(7, 391, 24):
        coeffs = recover(n, 1, 95)
        assert coeffs[0] == n
        for k in range(7, n+1, 24):
            expected = 0
            for d in range(1, isqrt(n)+1):
                if n % (d*d) == 0 and all(d % (p*p) for p in range(2, isqrt(d)+1)):
                    index = n//(d*d)//24
                    expected ^= (q_power(k, index) >> index) & 1
            assert (k in coeffs) == expected
            stats["Faber"] += 1
        assert (7 in coeffs) == primitive(n)
        stats["base polynomials"] += 1

    # The full q-section of X^h Tr(X_N^-m), including the negative powers.
    for n in range(7, 199, 24):
        h, m, u, last = 103, 49, 32, 95
        cap = u*last
        coeffs = recover(n, m, cap)
        selected = [(k-h)//u for k in coeffs if (k-h) % u == 0]
        assert all(k >= 0 and k % 3 == 0 for k in selected)
        assert (0 in selected) == primitive(n)
        _, word = tate(n, m, cap)
        product = multiply(word, power(euler((cap+m*n)//24), h, (cap+m*n)//24),
                           (cap+m*n-h)//24)
        for degree in range(-((m*n-h)//u), last+1):
            i = u*degree+m*n-h
            actual = (product >> (i//24)) & 1 if i % 24 == 0 else 0
            expected = sum((reciprocal(k, (last+k)//24) >> ((degree+k)//24)) & 1
                           for k in selected if degree+k >= 0 and (degree+k) % 24 == 0)
            assert actual == expected % 2
            stats["section terms"] += 1
        stats["section polynomials"] += 1
    print("Jet", dict(stats))


def price():
    wheel = list(wheels())[-1]
    starts, exponent, bits, floor, before, path = next(schedule(wheel))
    assert (starts, exponent, bits) == (172, 23, 23)
    first, pair, bad = per_slot(wheel)
    delta = Fraction((1 << bits)*bad, SCALE)
    assert before+delta < Fraction(1, 2) < floor+delta
    assert 3*(D_BITS-1) > 2*K
    with localcontext() as ctx:
        ctx.prec = 65
        failure = Decimal(1)
        for _, count, n in path:
            if not count:
                continue
            probability = Decimal(first*n-pair*n*(n-1)-1)/SCALE
            even = Decimal(1)
            for _ in range(abs(count)):
                even = even*(1-probability)+(1-even)*probability
            failure *= even
        check = Decimal(".998")-failure-256*Decimal(2)**-80
        exact = Decimal((floor+delta).numerator)/(floor+delta).denominator
        assert 0 <= check-exact < Decimal("1e-22")
    print("Floor", float(floor), "credit", float(delta), "cyclic", float(floor+delta),
          "previous", float(before+delta))


if __name__ == "__main__":
    controls()
    low_jet()
    price()
