"""Summand rectangles and an integer triangular correction for all periods."""

from collections import Counter
from math import isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeisaffinecover import cyclic
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryshear import grids
from quadratic_line_radius_strip_singular_grid_cmspintail import factors
from theta_decode import Field, powers


def period(width, tiles):
    return ((7*tiles+8)*width**2 + 48*tiles-1)//(48*tiles)


def product(x, a, b, tiles):
    """Build each rectangle separately and retain all integer counts."""
    result = bytearray(x//12+1)
    lefts = [[] for _ in range(tiles)]
    for u in range(1, isqrt((x-1)//a)+1, 2):
        if u % 3:
            z = a*u*u
            lefts[z*tiles//x].append(z)
    rights = [b*v*v for v in range(1, isqrt((x-1)//b)+1, 2)]
    for i, group in enumerate(lefts):
        keep = [z for z in rights if (tiles-8*(i+1))*x <= 8*tiles*z < 8*(tiles-i)*x]
        for left in group:
            for right in keep:
                n = left+right
                assert (tiles-8)*x < 8*tiles*n < 8*(tiles+1)*x and n % 24 == 7
                result[n//24] += 1
    return result


def addresses(grids_in, size, q, tags):
    expected = 0
    inputs = []
    for x0, y0 in grids_in:
        for y in (y0, y0+3*size//8):
            for b in (x0-size, x0):
                for j in range(q):
                    signed = b+size//q*j
                    n = 2*y*y-signed*signed
                    if not signed % 3 or not max(size*size//8, y*y+1) <= n < size*size:
                        continue
                    tag = tags[len(inputs)]
                    inputs.append(((2*y*y-b*b-7)//8, b, j, tag))
                    divisors = 1
                    for _, e in factors(n):
                        divisors *= e+1
                    if divisors//2 % 2:
                        expected ^= tag
    return inputs, expected


def table(bits, length):
    return cyclic(bytearray(x & 1 for x in bits), length)


def check(wheel, k, d, s):
    size, q = wheel << k, 1 << s
    x, unit = size*size, size//(4*q)
    starts = list(grids(size, q, d, wheel))
    field = Field(8)
    tags = powers(field, field.generator(85), 85)
    samples = [addresses(starts[i:i+2], size, q, tags) for i in range(0, len(starts), 2)]
    stats = Counter()
    for a, b in ((1, 6), (4, 3)):
        original = product(x, a, b, 1)
        for tiles in (1, 2, 4, 8, 16):
            bits = product(x, a, b, tiles)
            selected = slice((x//8+16)//24, (x-8)//24+1)
            assert bits[selected] == original[selected]
            for h in range(s):
                classes = 1 << h
                width = q//classes
                low = 4*unit*unit*classes*classes
                high = period(width, tiles)
                full = table(bits, low*high)
                short = table(bits, low*(high-1)) if high > 1 else None
                for inputs, expected in samples:
                    answer = wrong = naive = skipped = 0
                    for origin, base, j, tag in inputs:
                        n, t = divmod(j, classes)
                        linear = (2*t+classes)*j-t*(t+classes)
                        m = origin-unit*base*j-2*unit*unit*linear
                        triangular = n*(n-1)//2
                        quotient, correction = divmod(triangular, 3)
                        assert (m-low*correction) % 3 == 0
                        address = (m-low*correction)//3
                        target = address-low*quotient
                        assert full[target % len(full)] == bits[target] % 2
                        if full[target % len(full)]:
                            answer ^= tag
                        if short and short[target % len(short)]:
                            wrong ^= tag
                        if full[(m//3-low*quotient) % len(full)]:
                            naive ^= tag
                        if full[address % len(full)]:
                            skipped ^= tag
                    assert expected == answer
                    stats["words"] += 1
                    stats["zero"] += expected == 0
                    stats["one cell"] += high == 1
                    stats["three divides"] += high % 3 == 0
                    stats["short"] += short is not None and wrong != answer
                    stats["remainder"] += naive != answer
                    stats["quotient"] += skipped != answer
    print("Shape", wheel, k, d, s, dict(stats))
    return stats


if __name__ == "__main__":
    totals = Counter()
    for shape in ((5, 6, 3, 2), (7, 6, 3, 2), (5, 7, 4, 3)):
        totals.update(check(*shape))
    assert all(totals.values()) and 0 < totals["zero"] < totals["words"]
    print("Totals", dict(totals))
    for width in (2, 4, 8, 16, 64, 256, 1024, 16384):
        print("Width and periods", width, [period(width, t) for t in (1, 2, 4, 8, 16)])
