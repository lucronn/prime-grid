"""Affine response of dyadic spectral quotients and its even-slot projection."""

from collections import Counter
from math import gcd

from quadratic_line_radius_strip_singular_grid_cmcubic import ALT, START
from quadratic_line_radius_strip_singular_grid_cmdyadic import positions
from quadratic_line_radius_strip_singular_grid_cmnextdigits import census, roots_through
from quadratic_line_radius_strip_singular_grid_cmslope import add, mult, power, translate


def terms(*degrees):
    return sum(1 << j for j in degrees)


def select(poly, k):
    return sum(1 << j for j in positions(poly) if j & k == k)


def interior(m):
    def lift(poly):
        return poly ^ ((poly ^ translate(poly)) << m)

    a = lift(terms(m-3, m-1))
    b = lift(terms(m-10, m-6, m-2, m-1))
    b ^= translate(terms(m-6, m-3, m-2, m-1)) << m
    b ^= terms(m+4, m+8, 2*m+4, 2*m+8)
    assert a >> (2*m-6) & 1 and b >> (2*m-4) & 1
    assert a >> (m+3) & 1 and b >> (m+2) & 1
    high = terms(2*m+6, 2*m+4)
    low = terms(m-3, m-2)
    c0 = (select(a, 1) << 3) ^ high ^ low
    c1 = translate(select(a, 1) ^ select(a, 3) ^ select(b, 1) ^ select(b, 2) ^ high) ^ low
    mask = (1 << m)-1
    r0, r1 = c0 ^ terms(m, 2*m), c1
    for poly in (r0, r1):
        assert poly & 1 == poly >> m & 1 == (poly & mask).bit_count() % 2 == 0
    k = lift(r0 & mask) ^ (translate((r0 ^ r1) & mask) << m)
    assert k.bit_length() <= 2*m
    assert (k ^ r0) % (2 << m) == (translate(k) ^ r1) % (2 << m) == 0
    assert (k ^ c0) >> m & 1


def derivative(value):
    return select(value, 1) >> 1


def times_y(value):
    return value ^ (value << 1)


def response(root, width):
    mask = (1 << width)-1
    period = 1 << (width-1).bit_length()
    inverse = power(root, 3*period-1, width)
    a, b = mult(tuple(map(derivative, root)), inverse, mask)
    return times_y(2 ^ (a << 2)) & mask, times_y(b << 2) & mask


def raw_change(roots, i, n, gap, width):
    """Take the power first, then subtract and strip the leading z power."""
    offset = 4*gap-2
    bits = offset+width
    period = 1 << (bits-1).bit_length()
    old = power(roots[i], n % (3*period), bits)
    new = power(roots[i+gap], n % (3*period), bits)
    factor = power((11, 0), (-n*gap) % period, bits)
    diff = old[1] ^ mult(new, factor, (1 << bits)-1)[1]
    assert diff & ((1 << offset)-1) == 0
    return diff >> offset


def group_checks(roots, width):
    mask = (1 << width)-1
    stats = Counter()
    for n in (3, 5, 7, 9, 11, 13, START, ALT):
        period = 1 << (width-1).bit_length()
        values = [power(g, n % (3*period), width)[1] for g in roots[:period]]
        changes = [raw_change(roots, i, n, 8, width) ^ raw_change(roots, i, n, 16, width)
                   for i in range(period)]
        overshoots = range(n) if n < 100 else (0, 1, 2, 3, 5, 43, n//2, n-1)
        for x in overshoots:
            i = x*pow(n, -1, period) % period
            tail = delta = 0
            for j in range(1+(width-1)//(2*n)):
                place = (i+j) % period
                tail ^= values[place] << (2*n*j)
                delta ^= changes[place] << (2*n*j)
                stats["later terms"] += j > 0
            delta &= mask
            expected = times_y((tail << 1) ^ (derivative(tail) << 2)) & mask
            assert delta == expected
            stats["normalized tails"] += 1
            stats["nonunit"] += x != 0 and gcd(x, n) > 1
            stats["omitting 1/z"] += delta != times_y(derivative(tail) << 2) & mask
            if n > 100:
                continue
            for size in (4, 8, 16):
                if size > n+2*x+width-2:
                    continue
                modulus = (1 << size)-1
                words = translate((tail << (n+2*x)) & modulus)
                observed = translate((delta << (n+2*x-2)) & modulus)
                assert observed == select(words, 1)
                stats["even slots"] += size//2
                stats["odd slots"] += size//2
                stats["odd changes"] += observed.bit_count()
                stats["even ones in original"] += (words ^ observed).bit_count()
    assert stats["odd changes"] and stats["even ones in original"] and stats["omitting 1/z"]
    print("Ray checks", dict(stats))


if __name__ == "__main__":
    for ratio in (16, 32, 64, 128, 256, 512):
        interior(ratio)
    print("Interior polynomial checks", 6)
    width = 14
    roots = roots_through(32, 62+width)
    rows = census(roots, width)
    for gap in (4, 8):
        orders = Counter()
        for i, root in enumerate(roots[:16]):
            change = add(rows[gap][i % gap], rows[2*gap][i % (2*gap)])
            a, b = add(change, response(root, width))
            remainder = a | b
            first = (remainder & -remainder).bit_length()-1 if remainder else width
            orders[first] += 1
        print("First difference from derivative, or precision", gap, dict(orders))
        if gap == 8:
            assert orders == {width: 16}
    group_checks(roots, width)
