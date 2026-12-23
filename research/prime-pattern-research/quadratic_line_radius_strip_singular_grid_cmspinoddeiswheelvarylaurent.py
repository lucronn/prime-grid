"""Literal Laurent coefficients, binary sections and real inert divisibility."""

from collections import Counter
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalpull import (
    dilate, indices, multiply, positive_pairs, unit_inverse,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryhecke import divisors, euler
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryorbit import weights
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryrough import ordinary
from structure import primes_through


def power(a, exponent, limit):
    result = 1
    for i in indices(exponent):
        result = multiply(result, dilate(a, 1 << i, limit), limit)
    return result


def terms(n, j, stats):
    u = 8*j*j
    end = ((u+17)*n-7-3*u)//24
    unit = euler(end)
    inverse = unit_inverse(euler(end//n), end//n)
    inv_n = dilate(inverse, n, end)
    numerator = power(unit, 7+3*u, end)
    denominator = power(inv_n, u+17, end)
    raw = (multiply(numerator, denominator, end) >> end) & 1

    a = multiply(power(unit, 7, end), power(inv_n, 17, end), end)
    b = multiply(power(unit, 3, end//u), inv_n, end//u)
    section = 0
    for i in indices(b):
        position = end-u*i
        if (a >> position) & 1:
            section ^= 1
            stats["negative visits"] += 7-17*n+24*position < 0
    assert section == raw
    # Within the larger of two successive levels use the actual Laurent shift.
    if j >= 2:
        previous = u//4
        previous_shift = previous*(n-3)//8
        longer = multiply(power(unit, 3, end//previous), inv_n, end//previous)
        diff = dilate(longer, previous, end) << previous_shift
        diff ^= dilate(b, u, end)
        change = (multiply(a, diff, end) >> end) & 1
    else:
        change = 0
    return raw, change


def h(n, j):
    return sum(ordinary(n-24*j*j*s*s) for s in range(1, isqrt(n//24)//j+1, 2)) % 2


def compare():
    stats = Counter()
    first = None
    for n in range(7, 775, 24):
        target = len(positive_pairs(n, 1, 6)) % 2
        previous = None
        for j in (1, 2, 4):
            raw, change = terms(n, j, stats)
            if previous is not None:
                assert change == raw ^ previous
                stats["differences"] += 1
                stats["nonzero differences"] += change
            previous = raw
            direct = extra = 0
            for i in indices(weights(j)[0]):
                scale = 1+24*i
                direct ^= h(scale*n, j)
                for d in divisors(gcd(n, scale))[1:]:
                    extra ^= h(scale*n//(d*d), j)
                    stats["extra"] += 1
            assert raw == direct and raw ^ extra == target
            stats["uncharged errors"] += extra
            if extra and first is None:
                first = j, n
            stats["checks"] += 1
    print("Laurent", dict(stats), "first omission", first)


def wheel():
    for j in (1, 2, 4, 8, 16, 32, 64, 128):
        mask = weights(j)[0]
        bound = 8*j*j+17
        active = []
        count = 0
        for p in primes_through(bound//5):
            if p <= 1024 or p % 8 in (1, 7):
                continue
            hits = [scale for scale in range(p*(p % 24), bound+1, 24*p)
                    if (mask >> (scale//24)) & 1]
            if hits:
                active.append(p)
                count += len(hits)
        print("Wheel", j, "weight", mask.bit_count(), "primes", len(active),
              "first", active[:3], "visits", count)
    stats = Counter()
    for p in (11, 13, 19, 29, 37, 43, 53):
        assert pow(2, (p-1)//2, p) == p-1
        for h0 in (129*p, 129*p+6):
            stripe = -pow(24, -1, p) % p
            for i in range(2*p):
                t = 1+24*i
                n = h0*h0-2*t*t
                assert 2*t < h0 and n % 24 == 7
                predicted = h0 % p == 0 and i % p == stripe
                assert predicted == (n % p == 0)
                if predicted:
                    assert n % (p*p) == 0
                stats["positions"] += 1
                stats["hits"] += predicted
                stats["height alone"] += (h0 % p == 0) != predicted
    print("Inert", dict(stats))


if __name__ == "__main__":
    compare()
    wheel()
