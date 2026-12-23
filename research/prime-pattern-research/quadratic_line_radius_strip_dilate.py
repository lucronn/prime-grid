"""Dilated theta masks, local zeros and finite support checks."""

from collections import Counter
from fractions import Fraction as F
from math import isqrt

from quadratic_line_radius_strip_cubic_proof import log_bounds
from quadratic_line_radius_strip_other_forms import offset
from quadratic_line_radius_strip_riesel import mark
from quadratic_line_radius_strip_square_budget import (
    EPS, HEIGHT, LEVEL, LO, SLOTS, constants,
)
from quadratic_line_radius_strip_ternary_line import positive, trial


MASKS = (("T2", 2, 5), ("T4", 0, 13), ("E2", 4, 11), ("E1", 0, 0))


def bounds():
    constants()
    y = 2**24
    log2 = F(".693147")
    assert F(175_000_001, 24*y) < log_bounds(F(47, 30))[0]
    assert 2*LEVEL+54+120 < HEIGHT
    pair = 2*(47/(LEVEL*log2))**2+2*EPS
    assert pair < F("1.25e-12")
    assert 166_096_406-HEIGHT < -120
    false = 60*(1+EPS)/(y*(HEIGHT-120)*log2)+F(1, 2**60)+EPS
    assert false < F("4e-14")
    surviving = (1-EPS)*LO/SLOTS-65_536*(pair+false)
    assert surviving > F("4e-8") > F(1, 2**25)
    assert HEIGHT-25-166_096_409 == 6_008_905
    assert HEIGHT-72-166_096_409 > 6_000_000
    assert 157_931_724-33-78_965_865 > 78_965_825
    print("Pair, shifted composite and surviving", float(pair), float(false), float(surviving))


def square(n):
    return isqrt(n)**2 == n


def included(name, gap):
    if gap < 0 or gap % int(name[1]):
        return False
    return square(1+(8 if name[0] == "T" else 24)*(gap//int(name[1])))


def reduced(name, r):
    if name == "E1":
        return 0 if r % 2 else mark(12*r+7)
    if name == "T4":
        return positive(24*r+25, 24) % 2
    if name == "E2":
        return positive(8*r+5, 4) % 2
    n = 24*r+19
    return sum(3*isqrt((n-16*y*y)//3)**2+16*y*y == n
               for y in range(1, isqrt(n//16)+1, 2)) % 2


def forced(name, h, p):
    return h % 2 if name == "E1" else (24*h+12) % (p*p) == 0


def small_coefficients(limit):
    mask = (1 << limit)-1
    bits = 1
    for scale in (1, 4, 8):
        for d in range(scale, limit, scale):
            bits = (bits ^ (bits << d)) & mask
    for name, shift, p in MASKS:
        product = 0
        for d in range(limit):
            if included(name, d):
                product ^= bits << d
        count = changed = 0
        for r in range(limit):
            value = (product >> r) & 1
            assert value == reduced(name, r)
            h = r-shift
            if h >= 0 and forced(name, h, p):
                assert not value
                count += 1
                changed += (bits >> h) & 1
        print(name, "checked, forced, changed at singleton", limit, count, changed)


def miniature(a, p):
    w = 3**((a+1)//2)*p
    u, scale = w//3, w*w//3
    step, top = 8*w*w, 3**(3*a-1)
    c = offset(w)
    c += w*w*((5-c) % 8)
    first = top//2+1+(c-top//2-1) % step
    labels = range(first, top, step)
    indices = [(n-13)//24 for n in labels]
    flags = [positive(n, 4) % 2 for n in labels]
    stats = Counter()
    for i, h in enumerate(indices):
        assert flags[i] or not trial(labels[i])
        for name, shift, prime in MASKS:
            full = reduced(name, h+shift)
            clipped = sum(f for f, t in zip(flags, indices)
                          if included(name, h+shift-t)) % 2
            stats["queries"] += 1
            stats["changed"] += full != clipped
            if forced(name, h, prime):
                assert not full
                stats["forced"] += 1
                stats["forced changed"] += full != clipped
        projected = h+(u*u-1)//8
        assert scale == 3*u*u
        left = right = 0
        for j, t in enumerate(indices):
            left |= included("E1", (h-t)//scale) << j
            gap = projected-t
            right |= (gap >= 0 and square(8*gap+1)) << j
            assert left == right
            stats["prefixes"] += 1
        stats["projected terms"] += left.bit_count()
    print("Toy", a, p, len(indices), dict(stats))


def transposition():
    for a in range(1, 8):
        m = 3**a
        h = -pow(2, -1, m) % m
        assert len({j*(3*j-1)//2 % m for j in range(m)}) == m
        residues = {(h-2*k*(k+1)) % m for k in range(m) if (2*k+1) % 3}
        assert len(residues) == m//3
        assert all((1+24*s) % 3 == 1 for s in residues)
    for p in (5, 7, 11, 13, 17, 19):
        m = p*p
        h = ((2 if p == 7 else 1)-13)*pow(24, -1, m) % m
        k = 0 if p == 7 else (m-1)//2
        assert any((j*(3*j-1)//2+2*k*(k+1)-h) % m == 0 for j in range(m))
    print("Transposition classes at 3^7", len(residues))


def propagation():
    count = 0
    for length in range(1, 9):
        for gap in range(1, length+1):
            for name in ("E1", "T2"):
                taps = [gap*j for j in range((length-1)//gap+1) if included(name, j)]
                for word in range(1 << length):
                    product = 0
                    for tap in taps:
                        product ^= word << tap
                    for r in range(gap):
                        positions = range(r, length, gap)
                        first = next((i for i in positions if (word >> i) & 1), None)
                        assert first == next((i for i in positions if (product >> i) & 1), None)
                    count += 1
    print("Input and mask pairs", count)


if __name__ == "__main__":
    bounds()
    small_coefficients(8192)
    miniature(5, 7)
    miniature(7, 35)
    transposition()
    propagation()
