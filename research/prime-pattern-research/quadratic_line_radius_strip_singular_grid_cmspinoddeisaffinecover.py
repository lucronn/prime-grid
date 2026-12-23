"""Optimal square-address covers and a compressed shared unary product."""

from collections import Counter
from functools import cache
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryshear import grids, physical
from theta_decode import Field, powers


def minimum_cover(modulus, width):
    """Classify every intercept at each slope by its hit mask."""
    containing = [set() for _ in range(width)]
    for slope in range(modulus):
        masks = [0]*modulus
        for j in range(width):
            masks[(j*j-slope*j) % modulus] |= 1 << j
        for mask in masks:
            for j in range(width):
                if mask >> j & 1:
                    containing[j].add(mask)

    @cache
    def solve(target):
        if not target:
            return 0
        first = (target & -target).bit_length()-1
        return 1+min(solve(target & ~mask) for mask in containing[first])

    return solve


def covers():
    width = 12
    stats = Counter()
    example = None
    for k in range(1, 7):
        classes = 1 << (k//2)
        for odd_part in ((1, 3) if k % 2 else (1,)):
            modulus = odd_part << k
            solve = minimum_cover(modulus, width)
            stats["graphs"] += modulus**2
            for first in range(width):
                for end in range(first+1, width+1):
                    interval = (1 << end)-(1 << first)
                    if odd_part == 1:
                        assert solve(interval) == min(classes, (end-first+1)//2)
                        stats["full"] += 1
                    for hole in range(3):
                        active = interval & ~sum(1 << j for j in range(hole, width, 3))
                        predicted = min(classes, (active.bit_count()+1)//2)
                        actual = solve(active)
                        if k % 2:
                            assert actual == predicted
                            stats["active"] += 1
                        elif actual != predicted:
                            stats["even changes"] += 1
                            if example is None:
                                example = k, first, end, hole, actual, predicted
    print("Covers", dict(stats), "first even difference", example)


def compressed_product(c, d, length):
    """Enumerate individually truncated unary support, removing 3 | u."""
    def support(scale):
        for i in range(isqrt(2*length)+1):
            exponent = scale*i*(i+1)//2
            if exponent >= length:
                return
            if exponent % 3 == 0:
                yield exponent//3

    bits = bytearray(2*length//3+1)
    right = list(support(d))
    for p in support(c):
        for r in right:
            bits[p+r] ^= 1
    return bits


def cyclic(bits, length):
    result = bytearray(length)
    for i, bit in enumerate(bits):
        result[i % length] ^= bit
    return result


def pieces(batch, size, q, tags, product, expected, stats):
    """Read via exact two-point interpolation, keeping original real ranks."""
    unit = size//(4*q)
    rank = paired = 0
    requests = []
    for x0, y0 in batch:
        for y in (y0, y0+3*size//8):
            for b in (x0-size, x0):
                real = [j for j in range(q) if max(size*size//8, y*y+1)
                        <= 2*y*y-(b+4*unit*j)**2 < size*size]
                if not real:
                    continue
                active = [j for j in real if (b+4*unit*j) % 3]
                intercept = rank-real[0]
                base = (2*y*y-b*b-7)//8
                for z in range(0, len(active), 2):
                    pair = active[z:z+2]
                    first, last = pair[0], pair[-1]
                    stats["pairs"] += 1
                    for j in pair:
                        square = (first+last)*j-first*last
                        m = base-unit*b*j-2*unit*unit*square
                        assert m % 3 == 0 and square == j*j
                        if product[m//3]:
                            paired ^= tags[intercept+j]
                        requests.append((base, b, j, intercept, m//3))
                rank += len(real)
    assert paired == expected
    stats["pair words"] += 1
    return requests


def word(requests, table, q, unit, classes, field, tags, expected, stats):
    low, period, exact, short = table
    inverse = pow(3, -1, low*period)
    shorter_inverse = pow(3, -1, low*(period-1))
    rows = [[0]*period for _ in range(q//classes)]
    wrong_period = closed = 0
    for active_rank, (base, b, j, intercept, target) in enumerate(requests):
        n, t = divmod(j, classes)
        affine = (2*t+classes)*j-t*(t+classes)
        m = base-unit*b*j-2*unit*unit*affine
        correction = n*(n-1)//2
        assert m-low*correction == 3*target
        top, residue = divmod(m*inverse % (low*period), low)
        weight = tags[(intercept+t) % len(tags)]
        for h in range(period):
            if exact[residue+low*((top-h) % period)]:
                rows[n][h] ^= weight
        index = (m-low*correction)*shorter_inverse % len(short)
        if short[index]:
            wrong_period ^= tags[intercept+j]
        if exact[target % len(exact)]:
            closed ^= tags[active_rank]
    result = uncorrected = 0
    for n, row in enumerate(rows):
        correction = inverse*(n*(n-1)//2) % period
        result ^= field.mul(tags[classes*n], row[correction])
        uncorrected ^= field.mul(tags[classes*n], row[0])
    assert result == expected
    stats["words"] += 1
    stats["short"] += wrong_period != expected
    stats["linear"] += uncorrected != expected
    stats["closed"] += closed != expected


def check(wheel, height_bits, d, s):
    size, q = wheel << height_bits, 1 << s
    length, unit = size*size//8, size//(4*q)
    starts = list(grids(size, q, d, wheel))
    field = Field(8)
    tags = powers(field, field.generator(85), 85)
    stats = Counter()
    products = []
    for left, right in ((1, 6), (4, 3)):
        bits = compressed_product(left, right, length)
        tables = {}
        for h in range(s):
            classes = 1 << h
            low = 4*unit*unit*classes*classes
            period = (5*(q//classes)**2+15)//16
            assert gcd(3, low*period*(period-1)) == 1
            tables[classes] = (low, period, cyclic(bits, low*period),
                               cyclic(bits, low*(period-1)))
        products.append((bits, tables))
    for i in range(0, len(starts), 2):
        batch = starts[i:i+2]
        ranks, expected = physical(batch, size, q, tags, stats)
        assert ranks <= len(tags)
        for bits, tables in products:
            requests = pieces(batch, size, q, tags, bits, expected, stats)
            for classes, table in tables.items():
                word(requests, table, q, unit, classes, field, tags, expected, stats)
    print("Shape", (wheel, height_bits, d, s), dict(stats))
    return stats


def prices():
    q = 1 << 14
    max_real = isqrt(q*q//2)+1
    max_active = (2*max_real+2)//3
    print("Real, active and pair caps", max_real, max_active, (max_active+1)//2)
    for h in (0, 6, 8, 10, 11, 12, 13):
        classes = 1 << h
        width = q//classes
        period = (5*width**2+15)//16
        assert gcd(period, 3) == 1 and 16*period >= 5*width**2
        print("h, graphs, width, period, bytes, possible lifts", h, classes,
              width, period, 6*width*period, (width**2+2)//3)


if __name__ == "__main__":
    covers()
    prices()
    totals = Counter()
    for shape in ((5, 6, 3, 2), (7, 6, 3, 2), (5, 7, 4, 3)):
        totals.update(check(*shape))
    print("All", dict(totals))
    assert all(totals[c] for c in ("short", "linear", "closed"))
