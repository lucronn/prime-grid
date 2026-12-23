"""Partial conjugation on the CM shell, mixed prefixes and finite output costs."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import isqrt

from structure import primes_through
from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import coefficients, factor
from quadratic_line_radius_strip_singular_grid_cmspinoddeislocal import D_BITS, K, TINY, miss_upper
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole import (
    CAP, coordinates, envelope, full, mean_upper, trace_dual,
)


def mul(g, h):
    """Basis 1, omega, epsilon, epsilon omega."""
    a, b, c, d = g
    e, f, u, v = h
    re, im = c*u-d*v, c*v+d*u-d*v
    return (a*e-b*f+re, a*f+b*e-b*f+im,
            a*u-b*v+c*e-d*f+2*re,
            a*v+b*u-b*v+c*f+d*e-d*f+2*im)


def bar(g):
    a, b, c, d = g
    return a-b, -b, c-d, -d


def other(g):
    a, b, c, d = g
    return a+2*c, b+2*d, -c, -d


def orientation(g):
    for h in (g, bar(g)):
        for _ in range(3):
            a, b, c, d = h
            if a % 2 and b % 2 == c % 2 == 0 and d % 2:
                return h if a > 0 else tuple(-v for v in h)
            h = -b, a-b, -d, c-d
    raise AssertionError("missing orientation")


@lru_cache(None)
def inverse_data(pi):
    return trace_dual(pi), coordinates(pi)[2]


def divide(g, pi):
    adjugate, norm = inverse_data(pi)
    nums = mul(g, adjugate)
    if all(v % norm == 0 for v in nums):
        return tuple(v//norm for v in nums)
    return None


def valuation(g, pi):
    e = 0
    while (g := divide(g, pi)) is not None:
        e += 1
    return e


def generators():
    places = []
    for p, pi in ((5, (0, -1, 2, 0)), (7, (1, 0, 0, 1)),
                  (31, (1, 0, -1, 1)), (73, (-1, 1, 2, 0))):
        assert coordinates(pi)[2] == (p*p if p == 5 else p)
        assert divide(pi, bar(pi)) is None
        places.append((p, pi))
        if p != 5:
            assert divide(pi, other(pi)) is None
            assert divide(pi, bar(other(pi))) is None
            places.append((p, other(pi)))
    return places


def toggle(g, places, depth):
    n = coordinates(g)[2]
    for p, pi in places:
        if n % p:
            continue
        a, b = valuation(g, pi), valuation(g, bar(pi))
        if min(a, depth) == min(b, depth):
            continue
        if b > a:
            pi = bar(pi)
        inverse, norm = inverse_data(pi)
        change = mul(bar(pi), inverse)
        change = tuple(v * pow(norm, -1, 32) % 32 for v in change)
        h = g
        prefix = tuple(v % 32 for v in g)
        for _ in range(abs(a-b)):
            h = mul(divide(h, pi), bar(pi))
            prefix = tuple(v % 32 for v in mul(prefix, change))
        assert prefix == tuple(v % 32 for v in h)
        assert coordinates(h) == coordinates(g)
        return orientation(h), p
    return g, None


def square_in_base(a, b):
    norm = a*a-2*b*b
    if norm <= 0 or a <= 0 or isqrt(norm)**2 != norm:
        return False
    for sign in (1, -1):
        t = sign*isqrt(norm)
        if (a+t) % 2 or (a-t) % 4 or a < abs(t):
            continue
        u, v = isqrt((a+t)//2), isqrt((a-t)//4)
        if u*u + 2*v*v == a and 2*u*v == abs(b):
            return True
    return False


def correction(x, y, places, depth):
    """Independently count fixed classes from the real quadratic coordinates."""
    n = 2*y*y-x*x
    for p, pi in places:
        if p % 24 != 7 or n % p:
            continue
        u, v, _ = coordinates(pi)
        a, b = 2*y*v-x*u, x*v-y*u
        if a % p or b % p or not square_in_base(a//p, b//p):
            continue
        # Divide epsilon*(x+y*sqrt(2)) repeatedly by pi*bar(pi).
        a, b = x+2*y, x+y
        c, d = u+2*v, u+v
        e = 0
        while True:
            r, s = a*c-2*b*d, b*c-a*d
            if r % p or s % p:
                break
            a, b = r//p, s//p
            e += 1
        assert e % 2
        return min(depth, (e+1)//2)
    return 0


def toy(lo, hi):
    places = generators()
    series = factor(hi//2-1)
    bound = isqrt(4*hi//3)
    pairs = [(a, b, a*a-a*b+b*b) for a, b in product(range(-bound, bound+1), repeat=2)
             if a % 2 and b % 2 == 0 and a*a-a*b+b*b < hi]
    fibers = defaultdict(set)
    for a, b, w in pairs:
        if a < 0:
            continue
        for d, c, z in pairs:
            if lo <= w+z <= hi and (w+z) % 3:
                g = (a, b, c, d)
                x, y, _ = coordinates(g)
                if x % 4 == 1:
                    fibers[x, y].add(g)
    stats = Counter()
    for y in range(lo, hi+1, 2):
        if not y % 3:
            continue
        direct = coefficients(series, y)[0]
        radius = isqrt(2*y*y)
        for x in range(1-4*((radius+1)//4), radius+1, 4):
            fiber = fibers[x, y]
            assert len(fiber) == direct[(x-1)//4]
            stats["slots"] += 1
            stats["terms"] += len(fiber)
            for depth in (1, 2):
                keep = fixed = 0
                for g in fiber:
                    partner, p = toggle(g, places, depth)
                    if p is None:
                        keep += 1
                        continue
                    assert partner in fiber and toggle(partner, places, depth) == (g, p)
                    fixed += int(partner == g)
                    stats["swaps", p] += 1
                assert correction(x, y, places, depth) == fixed
                assert (len(fiber)-keep-fixed) % 2 == 0
                stats["fixed", depth] += fixed
                stats["missing corrections", depth] += (len(fiber)-keep) % 2
    print("Shell checks", lo, hi, dict(stats))
    return stats


def valuation_at_two(g):
    # In the basis 1,omega,sqrt(2),sqrt(2)*omega the two pairs have opposite parity of valuation.
    a, b, c, d = g
    return min(2*((z & -z).bit_length()-1) + ramified
               for z, ramified in ((a+c, 0), (b+d, 0), (c, 1), (d, 1)) if z)


def lift_checks():
    places = generators()
    samples = 0
    for _, pi in places:
        power = (1, 0, 0, 0)
        for j in range(1, 17):
            for _ in range(12):
                power = mul(power, pi)
            difference = tuple(v-w for v, w in zip(power, bar(power)))
            order = valuation_at_two(difference)
            if j == 1:
                baseline = order
                assert 4 <= order <= 242
            assert order == baseline + 2*((j & -j).bit_length()-1)
            samples += 1
    print("Ramified valuation checks", samples)
    for p in (5, 7):
        count = 0
        primes = [pi for q, pi in places if p == q]
        for g in product(range(p), repeat=4):
            if all((divide(g, pi) is None) == (divide(g, bar(pi)) is None) for pi in primes):
                count += 1
        assert count == ((p*p-1)**2+1 if p == 5 else ((p-1)**2+1)**2)
        print("Depth-one mass", p, count, p**4)

    pi = (1, 0, 0, -1)
    adjugate, norm = inverse_data(pi)
    fiber = [(0, 0, 0, 0)]
    for mod in (2, 4, 8, 16, 32, 64):
        lifts = []
        for g in fiber:
            for bits in product((0, mod//2), repeat=4):
                h = tuple(v+w for v, w in zip(g, bits))
                x, y, _ = coordinates(h)
                if (x-1) % mod == (y-2) % mod == 0:
                    lifts.append(h)
        fiber = lifts
        assert len(fiber) == 3*mod*mod//2
        if mod < 8:
            continue
        roots = [(a, 0, b, 0) for a, b in product(range(mod), repeat=2)
                 if (a*a+b*b-1) % mod == (2*b*(a+b)) % mod == 0]
        assert len(roots) == 8
        alpha = mul(pi, bar(pi))
        targets = set()
        for r in roots:
            u = mul(alpha, r)
            for _ in range(6):
                targets.add(tuple(z % mod for z in u))
                u = mul(u, (0, -1, 0, 0))
        delta = tuple(z * pow(norm, -1, mod) % mod for z in mul(bar(pi), adjugate))
        matches = sum(tuple(z % mod for z in mul(delta, mul(g, g))) in targets
                      for g in fiber)
        assert 0 < matches <= 384
        print("Modulus, fiber, conjugate coincidences", mod, len(fiber), matches)


def products(top):
    scale = 1 << 64
    exact = first = second = strike = scale
    bits = 0
    counts = Counter()
    for p in primes_through(top):
        if p < 5:
            continue
        bits += p.bit_length()
        if p % 24 in (1, 7):
            q, multiplicity = p, 2
            strike = (strike*(p-1)**4 + p**4-1)//p**4
        else:
            strike = (strike*(p*p-1)**2 + p**4-1)//p**4
            if p % 8 in (1, 7):
                continue
            q, multiplicity = p*p, 1
        counts[multiplicity] += 1
        den, num = q*q, (q-1)**2+1
        den2, num2 = q**4, (q-1)**2*(q*q+1)+1
        if multiplicity == 2:
            den, num = den*den, num*num
            den2, num2 = den2*den2, num2*num2
        if p % 24 != 7:
            exact = (exact*num+den-1)//den
        first = (first*num+den-1)//den
        second = (second*num2+den2-1)//den2
    assert 2*bits < 4*(1 << 20)
    ratios = [F(v, scale) for v in (exact, first, second, strike)]
    print("Limit, bits, types, exact, depth 1, depth 2, strike", top, bits,
          dict(counts), *map(float, ratios))
    return ratios


def price(s, ratio):
    first, second, false, late, exceptions = full(s)
    r = int(second/first)+1
    hit = (2*r*first-second)/(r*(r+1))
    z_max = 2*(1 << s)*envelope()[1]/((2*K-128)*F(693147180, 10**9)) + TINY
    marks = z_max + false + exceptions
    emissions = mean_upper(s)*ratio
    loss = late+exceptions+emissions/CAP+marks/(1 << 17)+TINY

    def credit(n):
        return 1 - miss_upper(hit, n) - n*loss - F(2, 1000)

    left, right = 0, 512
    assert credit(right) > F(1, 2)
    while right-left > 1:
        m = (left+right)//2
        if credit(m) < F(1, 2):
            left = m
        else:
            right = m
    assert credit(right-1) + F(2*right, 1 << 64) < F(1, 2)
    assert hit * (miss_upper(hit, right) - F(2*right, 1 << 64)) > loss
    return right, s, credit(right), emissions*right


def prices():
    assert 4+20+24+28+D_BITS-K <= -54_999_924
    products(65_536)
    ratios = products(1 << 20)
    for ratio in [F(1)] + ratios:
        n, s, credit, mass = min(price(s, ratio) for s in range(20, 25))
        screening = F(52, 10**6)*6542*(1 << 17)
        seconds = [(days*86400-screening)/n for days in (F(18070372, 10**5),
                                                        F(20384772, 10**5))]
        print("Roots, s, floor, mass, seconds", n, s, float(credit), float(mass),
              *map(float, seconds))


if __name__ == "__main__":
    a = toy(2, 64)
    b = toy(66, 128)
    for p in (5, 7, 31, 73):
        assert (a+b)["swaps", p] > 0
    assert (a+b)["missing corrections", 1] > 0
    lift_checks()
    prices()
