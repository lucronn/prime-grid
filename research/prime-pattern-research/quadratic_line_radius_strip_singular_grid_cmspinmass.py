"""Conditional primitive density, common-divisor controls and a certified Euler product."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd, isqrt

from flint import arb, ctx

from quadratic_line_radius_strip_singular_grid_cmfivebranch import START, step
from quadratic_line_radius_strip_singular_grid_cmspinjoin import spin


def primes(bound):
    sieve = bytearray([1])*(bound+1)
    for p in range(2, isqrt(bound)+1):
        if sieve[p]:
            sieve[p*p::p] = bytes((bound-p*p)//p+1)
    return [p for p in range(2, bound+1) if sieve[p]]


def chi8(x):
    return 1 if x % 8 in (1, 7) else -1


def epsilon(x):
    minus = 1 if x % 4 == 1 else -1
    five = 1 if x % 5 in (1, 4) else -1
    return minus*chi8(x)*five


@cache
def mobius_terms(n):
    terms = {1: 1}
    for p in range(2, isqrt(n)+1):
        if n % p:
            continue
        terms.update({d*p: -value for d, value in terms.items()})
        while n % p == 0:
            n //= p
    if n > 1:
        terms.update({d*n: -value for d, value in terms.items()})
    return terms


def constant(cutoff, degree):
    small = primes(cutoff)
    direct = arb(1)
    for p in small:
        if p > 5 and chi8(p) == 1:
            direct *= 1-arb(2)/(p*(p+epsilon(p)))

    @cache
    def log_l(t, twist):
        def character(x):
            return epsilon(x)**(t % 2)*chi8(x)**twist

        value = sum(character(x)*arb(t).zeta(arb(x)/40) for x in range(1, 40)
                    if gcd(x, 40) == 1)/40**t
        for p in small:
            if p not in (2, 5):
                value *= 1-arb(character(p))/p**t
        return value.log()

    tail = arb(0)
    for n in range(2, degree+1):
        coefficient = (-1)**(n+1)*(2**n-1)-1
        for j in range(1, degree//n+1):
            mu = mobius_terms(j).get(j, 0)
            if mu:
                t = n*j
                tail += coefficient*mu*(log_l(t, 0)+log_l(t, j % 2))/(2*t)
    bound = 2*cutoff*(arb(2)/cutoff)**(degree+1)/(1-arb(2)/cutoff)
    assert bound < arb(2)**-124
    result = direct*(tail+arb(0, bound.upper())).exp()
    assert result.rad() < arb(2)**-123
    print("Euler cutoff, degree, interval", cutoff, degree, result.str(40))
    return result


def direct_check(value):
    scale = 1 << 120
    direct = one_pole = reverse = scale
    disjoint = scale
    count = 0
    for p in primes(65536):
        if p <= 5 or pow(2, (p-1)//2, p) != 1:
            continue
        sign = 1 if pow(-10, (p-1)//2, p) == 1 else -1
        assert sign == epsilon(p) and chi8(p) == 1
        size = p*(p+sign)
        direct = direct*(size-2)//size
        one_pole = one_pole*(size-1)//size
        reverse = reverse*(p*(p-sign)-2)//(p*(p-sign))
        disjoint -= 2*scale//size
        count += 1
    loss = 2*scale//65536
    assert arb(direct-loss)/scale < value < arb(direct+count)/scale
    for control in (one_pole, reverse, disjoint):
        assert abs(control-direct) > loss+2*count
    print("Direct factors, lower, upper, controls", count, (direct-loss)/scale,
          (direct+count)/scale, [v/scale for v in (one_pole, reverse, disjoint)])


def local():
    full = Fraction(1)
    terms = {1: Fraction(1)}
    for p in (7, 17, 23, 31, 41, 47):
        roots = Counter(x*x % p for x in range(p))
        size = sum(roots[(8-12*u*u+8*u*v-3*v*v) % p]
                   for u, v in product(range(p), repeat=2))
        assert roots[8 % p] == 2 and size == p*(p+epsilon(p))
        prob = Fraction(2, size)
        full *= 1-prob
        terms.update({d*p: -x*prob for d, x in terms.items()})
    assert sum(terms.values()) == full
    print("Local intersections", len(terms), "survival", full)


def slices(first, last):
    stats = Counter()
    for r in range(first, last+1):
        m = min(5, r//2)
        logs = {pow(5, i, 4 << m): i for i in range(1 << m)}
        for s in (1, 2):
            raw = Counter()
            primitive = Counter()
            mobius = Counter()
            for signs in product((-1, 1), repeat=r+s):
                u, v, z = START
                for sign in signs:
                    u, v, z = step((u, v, z), sign)
                other = (-signs[0],)+signs[1:-1]+(-signs[-1],)
                t, a, b = spin(other, False)
                c = gcd(u, v)
                assert a == z and c == gcd(t, b)
                terms = mobius_terms(c)
                assert sum(terms.values()) == (c == 1)
                assert all(chi8(p) == 1 for p in terms)
                multiple = len(terms) >= 4
                stats["composite intersections"] += multiple
                stats["primitive"] += c == 1
                stats["words"] += 1
                y = logs[z % (4 << m)]
                for h in range(2, m+1):
                    key = signs[-s:], h, y % (1 << h)
                    raw[key] += 1
                    primitive[key] += gcd(t, b) == 1
                    mobius[key] += sum(terms.values())
            assert primitive == mobius
            stats["occupied slices"] += len(raw)
            stats["empty primitive"] += sum(primitive[k] == 0 for k in raw)
    print("Free lengths", first, last, dict(stats))


def production(value):
    k = 166490646
    for m, c in ((2, 41), (k//16, 41), (k//16+1, 74), (k//3-300, 74)):
        for suffix in (1, 128):
            r = k-suffix
            b = 288
            assert 2*(b+98) <= r-3*m
            assert suffix+c-b <= -86 and suffix+58+m-k//3 <= -114
            assert r >= 3*m+7 and r > 100000000
    survival = value+arb(0, arb(2)**-80)
    failure = 1-(1-arb(750)/4097)/survival
    assert failure > arb(1)/8
    print("Primitive probability and mask lower bound", survival.str(26), failure.str(25))


if __name__ == "__main__":
    ctx.prec = 192
    estimate = constant(61, 28)
    repeat = constant(127, 22)
    assert estimate.overlaps(repeat)
    direct_check(repeat)
    local()
    slices(6, 9)
    slices(10, 12)
    production(repeat)
