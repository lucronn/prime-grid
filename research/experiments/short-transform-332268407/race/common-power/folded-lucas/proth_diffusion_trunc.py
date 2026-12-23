"""Separate and evaluate the algebraic part of the even-index theta triangle."""

from functools import cache
from itertools import product
from math import isqrt
from time import process_time

from flint import ctx

from proth_diffusion_bridge import L
from proth_diffusion_core import ODDS
from proth_diffusion_highdigits import branches
from proth_diffusion_scalar import multiply, power, square
from proth_diffusion_sumhigh import lambert_unit, scale, theta


def section(rows):
    """Take the even section of a sum of t^d S^s A3^a A4^b A5^c h^r."""
    result = set()
    for d, s, a, b, c, r in rows:
        # Multiplying by t uses the second term of S=S^4+t or h=h^2+t A5^2.
        for i, j in product(range(1+s%2), range(1+r%2)):
            e5 = c+2*j
            e4 = b-e5%2
            e3 = a-e4%2
            for u, v, w in product(range(1+e5%2), range(1+e4%2), range(1+e3%2)):
                degree = d+i+j+7*u+3*v+w
                if degree % 2:
                    continue
                row = (degree//2, s//2+2*(s%2-i), (e3+1)//2-w, (e4+1)//2-v,
                       (e5+1)//2-u, (r+1)//2-j)
                result.symmetric_difference_update((row,))
    return frozenset(result)


@cache
def root_units(a, size):
    """Use series in t, retaining the individual Laurent orders."""
    roots = tuple(branches(a, 2, size))
    x_unit = square(roots[-1][1]) % (1 << size)
    h_unit = 0
    while True:
        following = (x_unit ^ (square(h_unit) << a)) % (1 << size)
        if following == h_unit:
            break
        h_unit = following
    s_unit = sum(1 << ((1 << i)-1) for i in range(0, size.bit_length(), 2))
    return (1, s_unit), *roots, (a, h_unit)


@cache
def constant(a, row):
    """Multiply by (t A5^2)^(-5) after the last section."""
    size = 96
    d, s, e3, e4, e5, r = row
    order, value = d-5, 1
    for exponent, (valuation, unit) in zip(
            (s, e3, e4, e5-10, r), root_units(a, size), strict=True):
        order += exponent*valuation
        value = multiply(value, power(unit, exponent, size), size)
    assert order > -size
    return value >> -order & 1 if order <= 0 else 0


def orbit():
    states = [frozenset({(0, 1, 1, 1, -2, 8)})]
    while True:
        following = section(states[-1])
        if following in states:
            start = states.index(following)
            break
        states.append(following)
    assert (start, len(states)) == (16, 18)
    masks = [sum((sum(constant(a, row) for row in rows) % 2) << i
                 for i, a in enumerate(ODDS)) for rows in states]
    assert all(mask.bit_count() % 2 == 0 for mask in masks)
    assert masks[-2:] == [0x65, 0x82]
    assert L-1 == 166_096_400
    actual = masks[start+(L-1-start) % 2]
    print("Preperiod, period, actual set", start, len(states)-start,
          [a for i, a in enumerate(ODDS) if actual >> i & 1])
    print("Masks", bytes(masks).hex(" "))
    return masks


def series(a, size):
    """Direct Lambert sum and restricted divisors in the original q coordinate."""
    h, g = 0, 0
    for first in (a, 32-a):
        for d in range(first, size, 32):
            for k in range(d, size, d):
                h ^= 1 << k
            n = 1
            while n*(16*n+d) < size:
                g ^= 1 << (n*(16*n+d))
                n += 1
    return h, g


def triangle_control(size):
    """Enumerate all even n on both sides of the strict triangle."""
    for a in ODDS:
        triangle = 0
        for n in range(2, (size-1)//a+1, 2):
            for sign in (1, -1):
                j = n if sign == 1 else n-1
                while j >= int(sign < 0):
                    shift = 16*(n*n-j*j)+a*sign*j
                    if shift >= size:
                        break
                    triangle ^= 1 << shift
                    j -= 1
        h, g = series(a, size)
        actual = multiply(theta(16, a, size), triangle, size)
        assert actual == (square(h) ^ g) % (1 << size)
    print("Triangle coefficients", len(ODDS)*size)


def direct_controls(masks, last):
    """Use raw q series for S, both theta series, and the two Lambert sums."""
    count = 0
    for i, a in enumerate(ODDS):
        size = (5*a << last)+17
        squares = sum(1 << (n*n) for n in range(1, isqrt(size-1)+1))
        numerator = theta(4, a, size, padding=16) % (1 << size)
        denominator = theta(64, 4*a, size)
        row = multiply(squares, numerator, size)
        row = multiply(row, power(denominator, -1, size), size)
        h, _ = series(a, 1+size//8)
        row = multiply(row, scale(h, 8), size)
        poles = power(lambert_unit(a, 5*a+17), -5, 5*a+17)
        for k in range(last+1):
            index = (5*a << k)+16
            actual = multiply(row, scale(poles, 1 << k), index+1) >> index
            assert actual == (masks[k] >> i & 1), (a, k)
            count += 1
    print("Direct constant terms", count)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    masks = orbit()
    triangle_control(1024)
    direct_controls(masks, 6)
    print("CPU seconds", round(process_time()-start, 4))
