"""Root-free q-adic band sums by two normalized Laurent determinant cuts."""
from collections import Counter
from functools import cache
from math import isqrt

from quadratic_line_radius_strip_singular_grid_cmcycle import closed_walks, determinant, graph
from quadratic_line_radius_strip_singular_grid_cmdyadic import multiply, square
from quadratic_line_radius_strip_singular_grid_cmrootcut import rational, times_unit
from quadratic_line_radius_strip_singular_grid_cmslope import eigenpair, power, scaled_table, translate


def shifted(poly, degree):
    return poly << degree if degree >= 0 else poly >> -degree


def local_determinant(coeffs, a, bits):
    radius = isqrt(2*bits-2)
    out = {}
    for j in range(max(0, 2*a-radius), 2*a+radius+1):
        shift = 2*a*(a-j)
        assert 256+shift >= bits
        poly = shifted(coeffs[j], shift) & ((1 << bits)-1)
        k = j-2*a
        assert (poly & -poly).bit_length()-1 == (k*k+1)//2
        out[k] = poly
    return out


def logarithmic(f, n, bits):
    """Compute [t^n] t F'/F by multiplying t F' by F, F^2, F^4, ..."""
    mask = (1 << bits)-1
    row = {k: p for k, p in f.items() if k % 2}
    step = 1
    while step < bits:
        new = Counter()
        for i, x in row.items():
            for j, y in f.items():
                new[i+j] ^= multiply(x, y, mask)
        row = {k: p for k, p in new.items() if p}
        f = {2*j: square(y, mask) for j, y in f.items() if 2*abs(j) < bits}
        step *= 2
    return row.get(n, 0)


def times_y(poly, exponent, bits):
    period = 1 << (bits-1).bit_length()
    return times_unit(poly, exponent % period) & ((1 << bits)-1)


def times_q(poly, exponent, bits):
    return times_y(poly << (2*exponent), exponent, bits)


def project(poly, m):
    """Return the representative with q degrees <m in the basis 1,z."""
    out = 0
    for j in range(m):
        pair = (poly ^ out) >> (2*j) & 3
        if j % 2 and pair & 1:
            pair ^= 2
        out ^= times_unit(pair, j) << (2*j)
    assert (poly ^ out) & ((1 << (2*m))-1) == 0
    return out


def checks():
    stats = Counter()
    coeffs = tuple(map(translate, determinant(graph(7))))
    walks = closed_walks(graph(3), 13)
    width = 64
    table = scaled_table(79, 16)
    roots = [eigenpair(i, 16, table) for i in range(width//2)]

    @cache
    def cut(a, n, bits):
        if bits <= n:
            return 0
        f = local_determinant(coeffs, a, bits)
        value = logarithmic(f, n, bits)
        short = logarithmic({k: p for k, p in f.items() if k >= 0}, n, bits)
        stats["omit negative powers"] += value != short
        stats["cuts"] += 1
        return value

    for n in range(1, 14, 2):
        values = [times_y(power(root, n, 16)[1], -n*i, 16)
                  for i, root in enumerate(roots)]

        def direct(t, m, bits):
            result = 0
            for i, value in enumerate(values):
                x = n*i-t*m
                if 0 <= x < m:
                    result ^= times_q(value, x, bits)
            return result

        def block(t, m, bits):
            lo = (t*m+n-1)//n
            hi = ((t+1)*m+n-1)//n
            result = 0
            if lo == hi:
                stats["empty"] += 1
            else:
                for a in (lo, hi):
                    offset = 2*(n*a-t*m)-n
                    result ^= shifted(cut(a, n, bits-offset), offset)
            result = times_y(result, -t*m, bits)
            assert result == direct(t, m, bits)
            stats["blocks"] += 1
            return result

        def geometric(poly, start, stride):
            value = 0
            for j in range(start, width//2, stride):
                value ^= times_q(poly, j, width)
            return value

        partial = 0
        for t in range(n):
            partial ^= geometric(project(block(t, 2, 4), 2), 2*t, 2*n)
        for m in (2, 4, 8):
            if m > 2:
                half = m//2
                for u in range(n):
                    value = block(2*u, half, 2*m)
                    correction = project(value, m) ^ project(value, half)
                    partial ^= geometric(correction, u*m, n*m)
            naive = 0
            for t in range(width//(2*m)):
                naive ^= times_q(project(direct(t, m, 2*m), m), t*m, width)
            assert partial == naive
            stats["fresh slots" if n > 7 else "first slots"] += width
        assert translate((partial << n) & 65535) == walks[n]
        stats["cone slots"] += 16

    for a in (2, 3, 4):
        bits = 32
        f = local_determinant(coeffs, a, bits)
        for n in (1, 5, 7):
            first = logarithmic(f, n, bits)
            for k in range(1, 5):
                change = bits-1-n-k
                altered = dict(f)
                altered[-k] ^= 1 << change
                diff = logarithmic(altered, n, bits) ^ first
                assert diff == int((n+k) % 3 != 2) << (bits-1)
                stats["sensitive" if diff else "zero control"] += 1

    assert stats["omit negative powers"] and stats["empty"]
    print("Two cuts", dict(stats))


def weights():
    stats = Counter()
    for n in (5, 7, 9, 11, 13):
        for period in (8, 16, 32, 64):
            for index in range(1, period):
                for level in range(3):
                    present = any(rational(n, 2*v-s, (index << level)-v, period << level)
                                  for v in range(2, n+1) for s in (0, 1))
                    if present:
                        stats[level] += 1
                        break
                assert present
    print("First active band", dict(stats))


if __name__ == "__main__":
    checks()
    weights()
