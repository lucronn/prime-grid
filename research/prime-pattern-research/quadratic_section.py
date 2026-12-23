"""Exact low-layer coordinates, affine graphs and signed slope recovery."""

from collections import Counter
from math import isqrt
from time import process_time

from pell import floor_sum
from quadratic_theta_block import M, progression, theta


def chart(t, modulus, scale):
    denominator = 1 + scale*t*t
    inverse = pow(denominator, -1, modulus)
    return -t*t*inverse % modulus, t*inverse % modulus


def solve_h(v, scale, rhs, modulus):
    """Double the number of valid bits of h+scale*h²+v²=rhs."""
    h = (rhs-v*v) % 2
    precision = 2
    while precision < modulus:
        precision = min(precision**2, modulus)
        error = h+scale*h*h+v*v-rhs
        h = (h-error*pow(1+2*scale*h, -1, precision)) % precision
    return h


def chart_controls():
    charts = carries = rows = 0
    for g in (3, 5, 7):
        scale = 1 << (g-2)
        for power in range(1, 12):
            modulus = 1 << power
            seen = set()
            for t in range(1, modulus, 2):
                h, v = chart(t, modulus, scale)
                assert v*pow(1+scale*h, -1, modulus) % modulus == t
                assert h == solve_h(v, scale, 0, modulus)
                seen.add(v)
                charts += 1
                for lift_h in (h-modulus, h):
                    for lift_v in (v, v+modulus):
                        norm = lift_h + scale*lift_h**2 + lift_v**2
                        quotient, rem = divmod(norm, modulus)
                        d = 1+scale*t*t
                        u = (d*lift_v-t)//modulus
                        w = (d*lift_h+t*t)//modulus
                        assert not rem and d*d*quotient == ((1-scale*t*t)*w+2*t*u
                                                              + modulus*(scale*w*w+u*u))
                        carries += 1
            assert len(seen) == modulus//2
        for r in range(3, 9):
            size = 1 << r
            modulus = 2*size**2
            patterns = set()
            for a in range(1, 2*size, 2):
                row = []
                h0 = solve_h(a, scale, 0, 2*modulus)
                slope = -a*pow(1+2*scale*h0, -1, size) % size
                for b in range(size):
                    v = a+2*size*b
                    high = (h0+4*size*slope*b) % (2*modulus)
                    h = (high+modulus//2) % modulus-modulus//2
                    quotient, rem = divmod(h+scale*h*h+v*v, modulus)
                    assert not rem and quotient % 2 == (modulus//2 <= high < 3*modulus//2)
                    row.append(quotient % 2)
                assert all(x != y for x, y in zip(row, row[size//2:]))
                patterns.add(bytes(row[size//8:5*size//8]))
                rows += 1
            assert len(patterns) >= size//4
    print("Chart points, lifted carries, parity rows", charts, carries, rows)


def affine_box(offset, slope, modulus, lower, upper, count, stats):
    """Report all (b,h) with h=offset+slope*b mod modulus in the box."""
    def prefix(stop):
        stats["floor sums"] += 2
        return (floor_sum(stop, modulus, -slope, upper-offset)
                - floor_sum(stop, modulus, -slope, lower-1-offset))

    stack = [(0, count, 0, prefix(count))]
    while stack:
        left, right, before, after = stack.pop()
        if before == after:
            continue
        if right-left == 1:
            first = lower+(offset+slope*left-lower) % modulus
            values = range(first, upper+1, modulus)
            assert len(values) == after-before
            for h in values:
                yield left, h
            continue
        mid = (left+right)//2
        current = prefix(mid)
        stack.extend([(left, mid, before, current), (mid, right, current, after)])


def recover(t, spacing, g, bits, stats):
    """Use a common norm residue through g+bits, then check exact slopes."""
    assert 8*spacing % (1 << (g+bits)) == 0
    modulus = 1 << bits
    step = 1 << ((bits+1)//2)
    rhs = (t-spacing-1) >> g
    assert 1+(rhs << g) == t-spacing
    scale = 1 << (g-2)
    limit = isqrt(t-1)
    lower, upper = -((limit+1) >> (g-1)), (limit-1) >> (g-1)
    vmax = isqrt((t-1) >> g)
    for a in range(1, min(step, vmax+1), 2):
        stats["prefixes"] += 1
        h0 = solve_h(a, scale, rhs, modulus)
        slope = -2*a*step*pow(1+2*scale*h0, -1, modulus) % modulus
        count = (vmax-a)//step+1
        for b, h in affine_box(h0, slope, modulus, lower, upper, count, stats):
            stats["points"] += 1
            x, v = abs(1+(h << (g-1))), a+step*b
            residual = t-x*x-(v*v << g)
            assert (residual-spacing) % (modulus << g) == 0
            square, rem = divmod(residual, spacing)
            if rem or square <= 0:
                continue
            s = isqrt(square)
            if s % 2 and s*s == square:
                stats["outputs"] += 1
                yield s, x, v << ((g-3)//2)


def signed_index(s):
    return ((s if s % 4 == 1 else -s)-1)//4


def benchmark():
    totals = Counter()
    for m in (10, 12, 14, 16, 18, 20):
        stats = Counter()
        elapsed = direct = 0
        for count in (3, 4, 5, 6, 7, 8):
            if 8*(2*count)**2 > 2**m:
                continue
            c, _, starts = progression(m, count)
            if not starts:
                continue
            samples = sorted({starts[0], starts[len(starts)//2], starts[-1]}) if m <= 16 else [starts[0]]
            for k in samples:
                t, spacing = 1+(k << m), c << m
                start = process_time()
                reference = [(s, x, y) for s in range(1, 2*count, 2)
                             for x, y in theta(t-spacing*s*s)]
                direct += process_time()-start
                for j in range(3):
                    g = 3+2*j
                    bits = m-g+min(m//3, c.bit_length()+2)
                    start = process_time()
                    points = list(recover(t, spacing, g, bits, stats))
                    elapsed += process_time()-start
                    expected = [p for p in reference if p[2] & -p[2] == 1 << j]
                    assert sorted(points) == sorted(expected)
                    stats["layers"] += 1
                    for width in (2, 3, 4, 5):
                        for a in range(width):
                            result = sum(signed_index(s) % width == a for s, _, _ in points)
                            check = sum((s-1-4*a) % (4*width) == 0 or (s+1+4*a) % (4*width) == 0
                                        for s, _, _ in expected)
                            assert result == check
                            stats["groups"] += 1
        totals.update(stats)
        print(m, dict(stats), "affine/direct CPU", round(elapsed, 6), round(direct, 6))
    print("Totals", dict(totals))
    for g in (3, 5, 7):
        bits = M-g+M//3
        assert M % 3 == 0 and M//3 < M-52
        print("g, modulus bits, log2 prefixes, parity rank log2 lower exponent",
              g, bits, (bits+1)//2-1, (M-g-1)//2-3)


if __name__ == "__main__":
    chart_controls()
    benchmark()
