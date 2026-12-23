"""Directed affine prices for reduced wheel depth, plus local pair controls."""

from fractions import Fraction as F
from math import gcd, prod

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryanchor import lower
from structure import primes_through


SCALE = 1 << 96
BITS = 332981292
LOG_LO = F("0.69314718055994530941")
LOG_HI = F("0.69314718055994530942")


def rates(bound, count, survival):
    inverse_lo = F(SCALE, survival+count)
    inverse_hi = F(SCALE, survival)
    low = inverse_lo/(BITS*LOG_HI)-F(1, 1 << 1000)
    high = inverse_hi/((BITS-27)*LOG_LO)*(1+F(1, 1 << 150))
    if bound < (1 << 23):
        high *= 1+F(1, bound)
    # Outward rounding at absolute precision 1e-14.
    unit = 10**14
    return inverse_lo, F(int(low*unit), unit), F(int(high*unit)+1, unit)


def schedule(a, b):
    miss = F(1)
    first = None
    for j in range(22, -1, -1):
        n = 1 << j
        miss *= 1-lower(n, a, b, 2)
        floor = 1-miss-F(".002002")
        if first is None and floor >= F(1, 2):
            first = 23-j, float(floor)
    return first, float(floor)


def scan():
    survival = SCALE
    size = count = 0
    wheel_lo = wheel_hi = 1
    shift = 0
    target = 1 << 20
    step = 1 << 16
    crossing = False
    for p in primes_through(1 << 23)+[1+(1 << 23)]:
        while p > target:
            q, a, b = rates(target, count, survival)
            first, full = schedule(a, b)
            if target & (target-1) == 0 or (first and not crossing) or (not first and target >= 1 << 20):
                assert wheel_lo.bit_length() == wheel_hi.bit_length()
                print(target, "count", count, "bits", size, "length", shift+wheel_lo.bit_length(), "Q", float(q),
                      "interval", float(a), float(b), "first", first, "full", full)
            crossing |= first is not None
            target += step
            if target > 1 << 23:
                return
        survival = survival*(p-1)//p
        size += p.bit_length()
        count += 1
        if p > 3:
            wheel_lo *= p
            wheel_hi *= p
            trim = max(0, wheel_lo.bit_length()-96)
            wheel_lo >>= trim
            wheel_hi = (wheel_hi+(1 << trim)-1) >> trim
            shift += trim


def local():
    tests = omitted = 0
    # Miniature wheel through five. Test all relevant external primes and CRT products.
    for i in range(-4, 4):
        for j in range(-4, i):
            gap = (4*i+1)**2-(4*j+1)**2
            assert gap == 8*(i-j)*(2*(i+j)+1)
            assert gap
            for p in (7, 11, 13, 17, 19):
                pairs = sum(1 for w in range(p) for a in range(p)
                            if (a-(4*i+1)**2*w*w) % p and (a-(4*j+1)**2*w*w) % p)
                ratio = F(pairs, (p-1)**2)
                assert ratio == (1 if gap % p else F(p, p-1))
                omitted += ratio != 1
                tests += 1
            for primes in ((7, 11), (7, 13), (11, 13)):
                modulus = prod(primes)
                avg = sum(prod(p-1 if gap*w*w % p == 0 else -1 for p in primes)
                          for w in range(modulus))
                expected = prod(p-1 for p in primes) if gcd(gap, modulus) == modulus else 0
                assert avg == modulus*expected
                tests += 1
    assert omitted
    print("Local", tests, "omitted", omitted)


if __name__ == "__main__":
    local()
    scan()
