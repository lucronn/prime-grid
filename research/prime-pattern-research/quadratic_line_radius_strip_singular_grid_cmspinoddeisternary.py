"""Centered wheel checks for ordinary and square-content ternary coefficients."""

from collections import Counter
from fractions import Fraction
from math import gcd, isqrt, prod

from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import coefficients, factor
from quadratic_line_radius_strip_singular_grid_cmspintail import factors
from structure import primes_through
from theta_decode import Field, powers


def content_counts(x, y):
    """Return ordinary, square-content and primitive positive-pair counts."""
    n = 2*y*y-x*x
    ordinary = square = primitive = 0
    for v in range(1, isqrt(n//6)+1, 2):
        u = isqrt(n-6*v*v)
        if u*u+6*v*v == n:
            assert u % 2
            common = gcd(x, u, v)
            assert y % common == 0
            ordinary += 1
            square += isqrt(common)**2 == common
            primitive += common == 1
    return ordinary, square, primitive


def triangular_product(length, left, right):
    """Binary product of two dilations of the triangular series."""
    result = bytearray(length)
    terms = [i*(i+1)//2 for i in range(isqrt(2*length)+1)]
    for first in terms:
        if left*first >= length:
            break
        for second in terms:
            exponent = left*first+right*second
            if exponent >= length:
                break
            result[exponent] ^= 1
    return result


def tiny(wheel):
    t = wheel*64
    stride, step = t//4, 3*t//8
    length = t*t//8
    unary = triangular_product(length, 1, 6)
    alternative = triangular_product(length, 4, 3)
    series = factor(t//2-1)
    rows = {y: coefficients(series, y)[0] for y in range(t//4, t, 2) if y % 3}
    field = Field(8)
    circle = powers(field, field.generator(17), 17)
    stats, composites = Counter(), Counter()
    for base in range(t//4, t//4+step, 2):
        if not base % 3:
            continue
        for start in range(1, stride, 4):
            n0 = 2*base*base-start*start
            if (n0+1) % 16 != 8 or gcd(n0, wheel) != 1:
                continue
            stats["grids"] += 1
            rank = expected = word = linear = 0
            for y in (base, base+step):
                for i in range(-4, 4):
                    x = start+stride*i
                    n = 2*y*y-x*x
                    if abs(x) >= y or not length <= n < t*t:
                        continue
                    assert n % 8 == 7 and gcd(n, wheel) == 1
                    stats["slots"] += 1
                    stats["negative"] += x < 0
                    stats["common"] += gcd(x, y) > 1
                    raw, square, primitive = content_counts(x, y)
                    assert square % 2 == rows[y][(x-1)//4] % 2
                    stats["primitive misses"] += (primitive ^ square) & 1
                    stats["ordinary changes"] += (raw ^ square) & 1
                    if not x % 3:
                        stats["holes"] += 1
                        assert raw == 0
                    else:
                        factorization = factors(n)
                        assert raw % 2 == prod(e+1 for _, e in factorization)//2 % 2
                        if factorization == [(n, 1)]:
                            stats["primes"] += 1
                            assert raw % 2 == square % 2 == 1
                        elif raw % 2:
                            assert sum(e % 2 for _, e in factorization) == 1
                            composites[n] += 1
                    if raw % 2:
                        expected ^= circle[rank]
                    # Form the shift from the constant, linear and quadratic pieces.
                    shift = (t*t-1-2*y*y+start*start)//8 + start*stride*i//4
                    bad_index = length-1-shift
                    if 0 <= bad_index < length and unary[bad_index]:
                        linear ^= circle[rank]
                    index = bad_index-stride*stride*i*i//8
                    assert index == (n-7)//8
                    assert unary[index] == alternative[index] == raw % 2
                    if unary[index]:
                        word ^= circle[rank]
                    rank += 1
            assert rank <= 17 and expected == word
            stats["linear misses"] += linear != word
    for n, count in composites.items():
        # The cofactor has valuations floor(e/2), including at its odd prime.
        cap = prod(2*(e//2)+1 for p, e in factors(n) if p % 8 in (1, 7))
        assert count <= cap
    stats["false norms"] = len(composites)
    stats["false slots"] = sum(composites.values())
    assert stats["ordinary changes"] and stats["linear misses"] and composites
    print("Wheel", wheel, dict(stats))


def charge():
    limit, scale = 65536, 1 << 80
    primes = primes_through(limit)
    inert = [p for p in primes if p > 1024 and p % 8 in (3, 5)]
    direct = Fraction(sum((scale+p*p-2)//(p*p-1) for p in inert), scale)
    tail = 384*(Fraction(1, limit*limit)+Fraction(1, 840*limit))
    log_bound = direct+tail
    cofactor = log_bound/(1-log_bound)
    print("Inert primes, log upper, tail, cofactor", len(inert), float(direct),
          float(tail), float(cofactor))
    density = Fraction(1)
    for p in primes:
        if p < 5:
            continue
        if p % 8 in (1, 7):
            density *= Fraction((p-1)**2, p*p)
        elif p <= 1024:
            density *= Fraction(p*p-1, p*p)
    rate = Fraction(7*(1 << 15), 4)/((2*166490646-325)*Fraction(693147180, 10**9)*density)
    previous = Fraction(354, 10**8)
    assert cofactor > previous
    false = rate*cofactor + Fraction(1, 1 << 96)
    print("False per grid upper", float(false))
    for n, old in ((680, 50280640), (681, 50308565), (682, 50330306)):
        floor = Fraction(old, 10**8) - n*rate*(cofactor-previous)
        print("Grids, floor rounded down to 9 places", n, int(10**9*floor))
        assert (floor > Fraction(503, 1000)) == (n >= 681)


if __name__ == "__main__":
    raw, square, primitive = content_counts(25, 50)
    assert (raw, square, primitive) == (5, 3, 2)
    print("Square-content control", raw, square, primitive)
    tiny(5)
    tiny(7)
    charge()
