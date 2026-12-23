"""Unequal positive-pair lower bounds for the two-bit routing sum."""

from collections import Counter
from fractions import Fraction as F
from math import comb, isqrt, prod

from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryoccupied import odd_table, real, eisenstein
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice import SCALE, base_survival, extensions
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryshear import grids
from quadratic_line_radius_strip_singular_grid_cmspintail import divisors, factors


def weight(n):
    prime_powers = factors(n)
    if all(e == 1 and p % 24 in (1, 7) for p, e in prime_powers):
        return 4**len(prime_powers)
    return 0


def local():
    checked = failed = 0
    for alpha in (-1, 1):
        for beta in (-1, 1):
            a = [sum(alpha**j for j in range(e+1)) for e in range(17)]
            b = [sum(beta**j for j in range(e+1)) for e in range(17)]
            m = [x*y for x, y in zip(a, b)]
            f = [1, 4 if alpha == beta == 1 else 0]+[0]*15
            for e in range(17):
                upper = m[e]*b[e]
                assert sum(f[j]*f[e-j] for j in range(e+1)) <= upper
                failed += sum(m[j]*m[e-j] for j in range(e+1)) > upper
                checked += 1
    assert failed
    print("Local comparisons, unmodified convolution failures", checked, failed)


def tiny(wheel, k, d, s):
    size, q = wheel << k, 1 << s
    table = odd_table(size*size, 4, 3)
    stats = Counter()
    occurrences = Counter()
    for x0, y0 in grids(size, q, d, wheel):
        diagonal = unequal = square = 0
        for y in (y0, y0+3*size//8):
            for i in range(-q, q):
                x = x0+i*(size//q)
                n = 2*y*y-x*x
                if not (abs(x) < y and size*size//8 <= n < size*size and x % 3):
                    continue
                count = table[n]
                diagonal += count
                unequal += comb(count, 2)
                square += count*count
                occurrences[n] += 1
        assert (diagonal+2*unequal) == square
        stats["grids"] += 1
        stats["hits"] += diagonal
        stats["unequal"] += unequal
        stats["square"] += square
        stats["missed residue"] += (square-diagonal) % 4 != 0
    total = 0
    for n, times in occurrences.items():
        a = prod(e+1 if real(p) == 1 else 1-e % 2 for p, e in factors(n))
        b = prod(e+1 if eisenstein(p) == 1 else 1-e % 2 for p, e in factors(n))
        assert a == 2*times and b == 2*table[n]
        target = a*b*b
        total += target
        assert n > 32**2
        parts = [(r, weight(r)*weight(n//r)) for r in divisors(n)]
        both = sum(v for r, v in parts if r <= 32 or n//r <= 32)
        assert both == 2*sum(v for r, v in parts if r <= 32)
        assert both <= sum(v for _, v in parts) <= target
        stats["overlap failures"] += 2*sum(v for _, v in parts) > target
    assert total == 8*stats["square"]
    assert stats["missed residue"] and stats["overlap failures"]
    print("Tiny", (wheel, k, d, s), dict(stats))


def lower():
    ext = extensions((1, 7))[23]
    split, inert = base_survival()
    density = F(ext.survival*split*inert, SCALE**3)
    mean_base = F(15877*ext.lower_price, SCALE)
    residue = mean_base*4*density/(7*(1 << 15))
    adjusted = residue*(1-F(9, 1024))
    print("Density, first main, first residue, squarefree residue lower",
          *map(float, (density, mean_base, residue, adjusted)))
    k, d, wheel = 166490646, 111490646, ext.count+3352
    assert wheel == 142543 and adjusted > F(1, 32)
    loss = 6000+6*wheel
    long_margin = F(499, 1000)*(2*k-2-32_000_000)-loss-d-F(d+3, 3)
    short_margin = F(499, 1000)*2_000_000-loss
    print("Contour margins, floor", int(long_margin), int(short_margin))
    assert min(long_margin, short_margin) > 100000
    tiny_loss = F(1, 1 << 256)
    harmonic = (1-tiny_loss)*adjusted*30_000_000*F(693147, 10**6)
    print("Harmonic sum lower", float(harmonic))
    for q, starts in ((1024, 3552), (16384, 254)):
        squares = (1-tiny_loss)*F(7*q*2, 4)*adjusted*harmonic/density
        first_upper = F(16000*q, 16384)
        pairs = (squares-first_upper)/2
        count = int(starts*pairs)
        assert count > 10**12
        days = F(count*k, 8*320*10**9*86400)
        print("Width, squares, unordered/grid, unordered/block",
              q, int(squares), int(pairs), count)
        print("Microseconds ceilings, days per one and four coordinates",
              *(float(F(seconds*10**6, count)) for seconds in (15612801, 17612443)),
              float(days), float(4*days))


if __name__ == "__main__":
    local()
    for params in ((5, 6, 3, 2), (7, 6, 3, 2), (5, 7, 4, 3)):
        tiny(*params)
    lower()
