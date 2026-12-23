"""Diagonal energy and one bilinear mask for the regular and six-interval tilted laws."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import gcd, isqrt

import numpy as np

from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import signed_half
from quadratic_line_radius_strip_singular_grid_cmspinoddeislocal import multiplicities
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcreditmask import windows
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregular import rectangle
from structure import primes_through


def spectrum():
    stats = Counter()
    for d in range(4, 9):
        m = 1 << d
        h, t = np.indices((m, m))
        graph = (t % 4 == 1) & ((h*h-2*t*t+1-m) % (2*m) == 0)
        assert graph.sum() == m//2
        for e in (1, -1):
            x, y = 2*t+e*h, h+e*t
            part = graph & (h % 8 == (-e) % 8)
            original = (x % 4 == 1) & (y % 4 == 0) & ((2*y*y-x*x+1-m) % (2*m) == 0)
            assert np.array_equal(part, original)
            stats["transformed residues"] += part.size
        modes = np.fft.fft2(graph)/(m//2)
        conductor = m//np.gcd(np.gcd(h, t), m)
        assert np.max(abs(modes)**2*conductor) <= 32+1e-8
        stats["modes"] += modes.size
    print("Graph", dict(stats))


def universal(maximum, both=False):
    series = defaultdict(list)
    for b in range(1, isqrt(maximum)+1, 2):
        radius = isqrt((maximum-b*b)//2)
        for a in range(-radius, radius+1):
            for sign in ((1, -1) if both else (1,)):
                series[b*b+2*a*a].append((a, sign*b))
    if not both:
        for terms in series.values():
            assert len(terms) == len({a*b for a, b in terms})
    return series


def line(series, h, stats, verify):
    answer, omitted, removed = Counter(), Counter(), Counter()
    for l in range(1, 2*h//3+1, 2):
        left = series.get(2*h-3*l, ())
        right = series.get(l, ())
        for (a, b), (f, g) in product(left, right):
            t = a*b+3*f*g
            answer[t] += 1
            if verify:
                assert 2*t*t < h*h and t % 2
                omitted[a*b] += 1
                if a % 3 or b % 3:
                    removed[t] += 1
                if h % 8 == 7:
                    assert a % 2 and f % 2 == 0
                    if a % 4 != 1:
                        a, b = -a, -b
                    if (g+f) % 4 != 1:
                        f, g = -f, -g
                    u, v, c, w = a, b+a, g+f, -f
                    x, y = h+2*t, h+t
                    even = f
                else:
                    assert f % 2 and a % 2 == 0
                    if (b-a) % 4 != 1:
                        a, b = -a, -b
                    if f % 4 != 1:
                        f, g = -f, -g
                    u, v, c, w = b-a, a, f, f-g
                    x, y = 2*t-h, h-t
                    even = a
                assert u % 4 == c % 4 == 1 and v % 2 == w % 2 == 0
                assert 2*y == u*u+v*v+3*(c*c+w*w)
                assert 2*x == v*v+2*u*v-u*u-3*(w*w+2*c*w-c*c)
                if even:
                    other = a*b-3*f*g
                    diff = abs(2*t*t-2*other*other)
                    assert diff & -diff == 8*(even & -even)
                    stats["split signs"] += 1
                stats["raw terms"] += 1
    if verify:
        for t, w in answer.items():
            assert w == answer[-t]
            assert removed[t] == (w if (h*h-2*t*t) % 3 == 1 else 0)
        stats["omitted product changes"] += sum((answer[t] ^ omitted[t]) & 1 for t in answer.keys() | omitted.keys())
    return answer


@lru_cache(None)
def raw_weight(h, t):
    x, y = (h+2*t, h+t) if h % 8 == 7 else (2*t-h, h-t)
    if 2*t*t >= h*h:
        return 0
    return signed_half(x, y)


def regular(wheel, n):
    # d=4, a=b=1. Each signed strip begins at a multiple of 3DM/2.
    size = 3*n*wheel*32
    primes = set(primes_through(size*size//2))
    expected = {p for p in primes if p % 32 == 15 and p % 3 == 1 and gcd(p, wheel) == 1}
    one, both = universal(2*size), universal(2*size, True)
    stats, copies = Counter(), Counter()
    by_branch = Counter()
    for h in range(1, size, 2):
        if h % 8 not in (1, 7):
            continue
        left, right = rectangle(2*h//size, 1, 1)
        stride = (right-left)*size//(4*n)
        true = line(one, h, stats, True)
        four = line(both, h, stats, False)
        assert four == Counter({t: 4*c for t, c in true.items()})
        for edge in (left, -right):
            lower = edge*(size//4)
            for start in range(lower+1, lower+stride, 4):
                value = h*h-2*start*start
                if value % 32 != 15 or gcd(value, wheel) > 1:
                    continue
                if value % 3 != 1:
                    stats["removed at three"] += sum(true[start+j*stride] for j in range(n)) % 2
                    continue
                by_branch[h % 8] += 1
                stats["starts"] += 1
                marks = []
                for j in range(n):
                    t = start+j*stride
                    value = h*h-2*t*t
                    x, y = (h+2*t, h+t) if h % 8 == 7 else (2*t-h, h-t)
                    assert (x % 4, y % 4) == (1, 0) and x % 3 and y % 3
                    assert value == 2*y*y-x*x and value % 32 == 15
                    assert true[t] == raw_weight(h, t)
                    bit = multiplicities(x, y, value)[0] if value > 0 else 0
                    assert bit == true[t] % 2
                    if 2*abs(t) < h and value in primes:
                        copies[value] += 1
                        stats["single branch missed"] += h % 8 == 1
                    marks.append(bit)
                    stats["slots"] += 1
                parity = sum(marks) % 2
                assert sum(four[start+j*stride] for j in range(n)) % 8 == 4*parity
                both_roots = sum(true[start+j*stride]+true[-start-j*stride] for j in range(n))
                assert both_roots % 2 == 0
                stats["both signs lost"] += parity
                wrong = sum(true[start-j*stride] for j in range(n))
                stats["reversed stride"] += (wrong ^ parity) & 1
                if parity:
                    lo, hi = 0, n
                    while hi-lo > 1:
                        mid = (lo+hi)//2
                        child = sum(true[start+j*stride] for j in range(lo, mid))
                        assert child % 2 == sum(marks[lo:mid]) % 2
                        if child % 2:
                            hi = mid
                        else:
                            lo = mid
                        stats["child reads"] += 1
                    assert marks[lo]
                    stats["decoded"] += 1
    assert set(copies) == expected and max(copies.values()) == 1
    assert by_branch[1] == by_branch[7] > 0
    assert 0 < stats["single branch missed"] < len(copies)
    stats["prime copies"] += len(copies)
    area = F(3, 2)
    local = sum(gcd(h*h-2*t*t, wheel) == 1 for h, t in product(range(wheel), repeat=2))
    population = F(local*size*size, 9*wheel*wheel*16*n)*area
    assert stats["starts"] == population
    return stats


def old_mask():
    stats = Counter()
    for wheel, q in ((1, 5), (5, 3), (7, 3)):
        size = wheel*64*q
        r = F(2809, 16384)
        primes = set(primes_through(size*size//2))
        expected = Counter({p: 1+int(9*p < size*size) for p in primes
                            if p % 32 == 15 and p % 3 == 1 and gcd(p, wheel) == 1})
        copies = Counter()
        for h in range(1, size, 2):
            if h < r*size or h % 8 not in (1, 7):
                continue
            stride = wheel*(32 if h % 3 == 0 else 16)
            for start in range(1, stride, 4):
                value = h*h-2*start*start
                if value % 32 != 15 or gcd(value, wheel) > 1:
                    continue
                stats["starts"] += 1
                for left, right, _ in windows(h, size, r):
                    lo = -((2*start-left)//(2*stride))
                    hi = (right-2*start)//(2*stride)
                    for j in range(lo, hi+1):
                        t = start+j*stride
                        value = h*h-2*t*t
                        if value % 3 == 1 and value in primes:
                            copies[value] += 1
        assert copies == expected
        stats["prime copies"] += sum(copies.values())
    print("Six-interval", dict(stats))


if __name__ == "__main__":
    spectrum()
    stats = Counter()
    for wheel, n in ((1, 2), (1, 3), (1, 5), (5, 2)):
        stats.update(regular(wheel, n))
    print("Regular", dict(stats))
    old_mask()
