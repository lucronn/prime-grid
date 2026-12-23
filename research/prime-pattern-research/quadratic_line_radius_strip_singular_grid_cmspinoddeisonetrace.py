"""Concentration of the full high-coordinate test by a real trace and one Hensel step."""

from collections import Counter
from itertools import product
from math import isqrt
from random import Random

from quadratic_line_radius_strip_singular_grid_cmspinoddeiscolumn import (
    D_BITS, K, by_real, check, closest, draw_valid, integer_solve, lattice, plant,
    plus, reconstruct, scale, system, trace,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddeisisolate import dot, primitive, real_multiple, tangent
from quadratic_line_radius_strip_singular_grid_cmspinoddeistoggle import mul
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole import coordinates, gradient, trace_dual


def good_residues(l):
    mod = 1 << l
    if l == 2:
        candidates = product(range(4), repeat=4)
    else:
        candidates = (plus(r, scale(mod//2, bits)) for r in good_residues(l-1)
                      for bits in product(range(2), repeat=4))
    for r in candidates:
        x, _, norm = coordinates(r)
        if x % 4 == 1 and (norm+1) % (2*mod) == 0:
            yield r


def directions():
    for l in (3, 4, 5):
        mod = 1 << l
        counts = Counter()
        for r in good_residues(l):
            for b in range(1, mod, 2):
                image = tuple(x*b % mod for x in r)
                assert (coordinates(image)[2]+b**4) % mod == 0
                counts[image] += 1
        assert sum(counts.values()) == 3*mod**4//8 and max(counts.values()) <= 8
        print("Projected unit, images, incidences, peak", l, len(counts),
              sum(counts.values()), max(counts.values()))


def trace_cases():
    rng = Random(32418)
    for l in (10, 15):
        counts = Counter()
        m = 1 << l
        for _ in range(16):
            point = plant(rng, 4*l, l)
            r = tuple(x % m for x in point)
            for j, e in product(range(3), (0, 1)):
                t = l-j-1
                unit = plus(real_multiple(r, 1, 0), (m, 0, 0, 0))
                u = scale(1 << j, by_real(unit, (-1, 1) if e else (1, 0)))
                assert tangent(r, u, m)
                assert primitive(u) == (unit, 2*j+e)
                for a, b in product((0, 1, m//4), (1, 2, 3)):
                    w = real_multiple(unit, a, b)
                    assert trace(w, u) == (0, 0)
                    other = plus(point, scale(m, w))
                    assert trace(other, u) == trace(point, u)
                    norm = coordinates(other)[2]
                    high = (norm+1) % m**2 == 0
                    assert high == (dot(gradient(r), w) % (m//2) == 0)
                    h = 1 << (t-1)
                    inv = pow(coordinates(r)[2], -1, h)
                    ratio = [v*inv % h for v in mul(w, trace_dual(r))]
                    on_line = ratio[1] == ratio[3] == (ratio[0]+ratio[2]) % h == 0
                    counts["pairs"] += 1
                    if not high:
                        counts["off line without norm"] += not on_line
                        continue
                    assert on_line
                    counts["common norm"] += 1
                    value = min((abs(v) & -abs(v)).bit_length()-1 for v in w if v)
                    scalar = ratio[2]
                    assert (scalar & -scalar) == 1 << value
                    key = 1 << (t-2-value)
                    reduced, power = primitive(w)
                    assert power == 2*value+1
                    odd = scalar >> value
                    assert all((i-odd*j) % key == 0 for i, j in zip(reduced, r))
                    assert (coordinates(reduced)[2]+odd**4) % key == 0
        assert counts["off line without norm"] and counts["common norm"]
        print("Trace collisions", l, dict(counts))


def combination(basis, values):
    return tuple(dot(row, values) for row in zip(*basis))


def shadows():
    rng = Random(32420)
    for l in (4, 6):
        m = 1 << l
        stats = Counter()
        for _ in range(8):
            g = plant(rng, 4*l, l)
            r = tuple(v % m for v in g)
            x, y, _ = coordinates(g)
            seed, basis = lattice(r, x, y, m)
            w, vectors, _ = closest(plus(r, scale(m, seed)), [scale(m, row) for row in basis])
            raw = [tuple(v//m for v in row) for row in vectors]
            derivatives = [dot(gradient(w), row)//m for row in raw]
            assert all(dot(gradient(w), row) % m == 0 for row in raw)
            j = next(i for i, a in enumerate(derivatives) if a % 2)
            base = coordinates(w)[2]
            assert (base+1) % m**2 == 0
            seen = set()
            for bits in product(range(2), repeat=4):
                z = plus(w, combination(vectors, bits))
                xx, yy, _ = coordinates(z)
                assert (xx-x) % m**2 == (yy-y) % m**2 == 0
                assert tuple(v % m for v in z) == r
                assert coordinates(z)[2] % (2*m**2) == base % (2*m**2)
                seen.add(z)
            assert len(seen) == 16
            stats["shadows"] += len(seen)
            for fixed in product(range(2), repeat=3):
                image = Counter()
                for a in range(64):
                    values = fixed[:j]+(a,)+fixed[j:]
                    z = plus(w, combination(vectors, values))
                    change = coordinates(z)[2]-base
                    assert change % (2*m**2) == 0
                    assert dot(gradient(z), raw[j]) % (2*m) == m
                    image[change//(2*m**2) % 64] += 1
                    stats["completions"] += 1
                assert max(image.values()) <= 2
                stats["two-root fibers"] += sum(n == 2 for n in image.values())
        print("Shadow and derivative", l, dict(stats))


def scaled():
    rng = Random(32419)
    for k in (384, 768, 1536):
        h = round(k*D_BITS/(2*K))
        gap = 2*round(k*2_819_000/(2*K))
        points = {True: [], False: []}
        while min(map(len, points.values())) < 2:
            point = plant(rng, k, h)
            group = points[coordinates(point)[0] > 0]
            if len(group) < 2:
                group.append(point)
        for c in (gap, 2*gap):
            stats = Counter()
            l = k//3-c
            for point in points[True]+points[False]:
                check(point, k, 2*h, l, 2, stats, True, geometric=True)
            print("Scaled K, d, l, recovered, certified, empty, affine", k, 2*h, l,
                  stats["recovered"], stats["bounded certified"],
                  stats["certified empty"], stats["affine"])


def random_prefix(rng, k, d, l, s):
    mod = 1 << l
    while True:
        r = [rng.randrange(mod) for _ in range(4)]
        x, y, _ = coordinates(r)
        if x % 4 == 1 and y % 2 == 0:
            break
    pivot = next(i for i, v in enumerate(gradient(r)) if v % 2)
    for bit in range(2, l):
        if (coordinates(r)[2]+1) % (4 << bit):
            r[pivot] ^= 1 << bit
    x, y0, norm = coordinates(r)
    assert (norm+1) % (2*mod) == 0
    while True:
        y = (1 << (k-2))+y0 % mod+mod*rng.randrange(3 << (k-l-2))
        if y % 3:
            break
    x %= mod
    target = 1+2*y*y-(1 << d)
    for bit in range(l, d):
        if (x*x-target) % (4 << bit):
            x += 1 << bit
    x += rng.randrange(1 << (k-s-d)) << d
    assert (x*x-target) % (2 << d) == 0 and x % 4 == 1
    return tuple(r), x, y


def unplanted():
    rng = Random(32421)
    for k in (384, 768, 1536):
        d = 2*round(k*D_BITS/(2*K))
        l = k//3-2*round(k*2_819_000/(2*K))
        mod, stride = 1 << l, 1 << (k-2)
        stats = Counter()
        for _ in range(8):
            r, x0, y = random_prefix(rng, k, d, l, 2)
            w, u, v, det, columns, rhs = system(r, x0, y, mod, stride)
            limit = (isqrt(2*y)+max(map(abs, w)))//mod
            size = max(1, 16*limit*max(map(abs, u+v))//mod)
            result = integer_solve(columns, rhs, size, 4)
            if result is None:
                stats["inconsistent"] += 1
                continue
            answer, certified = result
            if not certified:
                stats["uncertified"] += 1
                continue
            point = reconstruct(w, u, v, det, mod, answer)
            good = (point is not None and draw_valid(point, k, d)
                    and coordinates(point)[1] == y and coordinates(point)[0] % stride == x0
                    and tuple(a % mod for a in point) == r)
            stats["hit" if good else "certified empty"] += 1
        print("Uniform feasible prefixes", k, dict(stats))


def bound(gap):
    l = K//3-gap
    p = (K-3*l)//2+500
    j = 2*p+1500
    t = l-j
    radius = K//2-l+2
    exceptional = 17+4*radius-3*t
    starts = 2*K-D_BITS-24-2
    direct = 3*l+16*p+300-starts+12
    uniform = 12*p+4301-l
    hits = 3*l+15*p+5807-starts+12
    assert l % 2 == 0 and radius < t-5 and exceptional < -1000
    assert D_BITS-2*l > p+502
    assert 17+4*(p+400+l//2)-2*l-2*j == -1383
    assert 17+4*(l//2-100)-2*l == -383
    print("Gap, l, P, J, t, direction, direct, uniform, hits",
          gap, l, p, j, t, exceptional, direct, uniform, hits)
    return direct, uniform, hits


if __name__ == "__main__":
    assert bound(2_618_000)[0] < -13000
    assert max(bound(2_819_000)[1:]) < -16000
    assert bound(2_820_000)[2] > 0
    directions()
    trace_cases()
    shadows()
    scaled()
    unplanted()
