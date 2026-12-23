"""Exact integer counts, density checks and error budgets for a signed slot."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, sqrt

from quadratic_line_radius_strip_singular_grid_cmspintail import divisors, factors


def form(a, b, c, d):
    return a*a+5*b*b+2*c*c+10*d*d, a*c+5*b*d


def theta(limit):
    values = Counter()
    axes = []
    for weight in (1, 5, 2, 10):
        bound = isqrt(4*limit//weight)
        axes.append(range(-bound, bound+1))
    for a, b, c, d in product(*axes):
        q, x = form(a, b, c, d)
        if q <= 4*limit and q % 8 == 0 and x % 2:
            values[q//4, x] += 1
    return values


def character(discriminant, n, inverse):
    value = 1
    for p, e in factors(n):
        if inverse and e > 1:
            return 0
        sign = pow(discriminant, (p-1)//2, p)
        assert sign in (1, p-1)
        if sign == p-1:
            value *= (-1)**e
        if inverse:
            value *= -1
    return value


def representations(n, weight):
    count = 0
    for w in range(1, isqrt(n//5)+1, 2):
        a = n-5*w*w
        z = isqrt(a//weight)
        count += z > 0 and weight*z*z == a
    return count


def integer_checks(data, first, last):
    stats = Counter()
    for y in range(first, last+1, 2):
        if y % 5 == 0:
            continue
        limit = isqrt(2*y*y)
        for x in range(1-4*((limit+1)//4), limit+1, 4):
            g = gcd(x, y)
            n = 2*y*y-x*x
            counts = {}
            for discriminant, scale, weight in ((-5, 1, 2), (-10, 2, 1)):
                actual = representations(scale*n, weight)
                inverted = sum(character(discriminant, m, True)*data[y//m, x//m]
                               for m in divisors(g))
                direct = sum(character(discriminant, m, False)*representations(scale*n//m**2, weight)
                             for m in divisors(g))
                assert 4*actual == inverted and 4*direct == data[y, x]
                counts[discriminant] = actual
            stats["slots"] += 1
            stats["common"] += g > 1
            stats["different"] += counts[-5] != counts[-10]
            stats["empty"] += not counts[-5]
            stats["omit content"] += 4*counts[-5] != data[y, x]
    assert stats["common"] and stats["empty"] and stats["different"]
    print("Centers and comparisons", first, last, dict(stats))


def binary_checks():
    shifts = tuple(product(range(2), repeat=4))
    seen = 0
    for x in (1, 3, 5, 7):
        low = list(shifts)
        for d in (4, 8, 16, 32):
            lifted = []
            for base in low:
                for delta in shifts:
                    v = tuple(s+d//2*t for s, t in zip(base, delta))
                    q, h = form(*v)
                    if q % (2*d) == 0 and (h-x) % d == 0:
                        lifted.append(v)
            assert len(lifted) == d*d
            low = lifted
            for a, b, c, w in low:
                count = sum((a*i+5*b*j+2*c*k+10*w*l) % 2 == 0
                            and (c*i+5*w*j+a*k+5*b*l) % 2 == 0 for i, j, k, l in shifts)
                assert count == 4
                seen += 1
    print("Independent final parity and first linear bits", seen)


def odd_checks():
    for p in (3, 5):
        counts = Counter()
        modulus = 9 if p == 3 else 5
        for v in product(range(modulus), repeat=4):
            q, h = form(*v)
            counts[q % p, h % modulus] += 1
        for y in range(1, p):
            for x in range(modulus):
                hits = counts[4*y % p, x]
                if p == 3:
                    assert hits == 8*27
                else:
                    assert hits == 50*int((2*y*y-x*x) % p in (2, 3))
    for p in (7, 11, 13, 17, 19, 23, 29, 31):
        pair = Counter((a*a+5*b*b) % p for a, b in product(range(p), repeat=2))
        for t in range(1, p):
            assert sum(pair[(t-2*n) % p]*f for n, f in pair.items()) == p**3-p
    print("Frozen densities checked at 3, 5 and eight good primes")


def smooth():
    # Each convolution is an average of shifts, including at both boundaries.
    lo, hi = 0, 25
    for width, repeats in ((1, 2), (2, 3)):
        radius = width*repeats
        offsets = [sum(v) for v in product(range(-width, width+1), repeat=repeats)]
        for x in range(-2*radius, hi+2*radius+1):
            lower = sum(lo+radius <= x+j < hi-radius for j in offsets)
            upper = sum(lo-radius <= x+j < hi+radius for j in offsets)
            assert lower <= len(offsets)*int(lo <= x < hi) <= upper
    print("Two-sided integer window bounds passed")


def budget():
    k, h, u, v = 166490646, 55745323, 108648096, 54999925
    edge, content, smooth_bits, cut, repeats = 15000000, 20000000, 2048, 100000, 1024
    boundary = 10+edge+(k+content)//2-u
    dual = 112+h-4*(edge-cut)
    fourier = h+1-repeats*(cut-smooth_bits)
    smoothing = 16-smooth_bits
    assert max(boundary, dual, fourier, smoothing) < -2000
    # tau(n) <= 32^(2^19) n^(1/20), using every possible small odd prime.
    assert all((e+1)**20 <= 32**20*2**e for e in range(64))
    assert 66**20 < 2*65**20
    tau = 5*(1 << 19)+(2*k+3+19)//20
    assert tau+100-content < -700000
    assert tau+100-v < -1000000
    assert 3*tau+100-u < -1000000
    print("Log2 errors, divisor bits", boundary, dual, fourier, smoothing, tau)
    b = 1 << 20
    lower = Fraction(11785113, 10**7)
    upper = Fraction(11785136, 10**7)
    assert lower**2 < Fraction(25, 18)
    assert Fraction(25, 18)*Fraction(b, b-2)**2 < upper**2
    for n in (7117969, 14235939, 28471879, 113887511):
        print("Slots, leading mean, lower, upper", n, n*5*sqrt(2)/6,
              float(n*lower), float(n*upper))


if __name__ == "__main__":
    values = theta(96)
    integer_checks(values, 2, 32)
    integer_checks(values, 34, 96)
    binary_checks()
    odd_checks()
    smooth()
    budget()
