"""Affine completion and concentration tests on the full coupled shell."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt
from random import Random

from flint import fmpz_mat

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole import D_BITS, K, coordinates, envelope, gradient


def dot(v, w):
    return sum(a*b for a, b in zip(v, w))


def rows(z):
    a, b, c, d = z
    y = (2*a-b, 2*b-a, 2*c-d, 2*d-c)
    x = (y[2]-y[0], y[3]-y[1], y[0]+y[2], y[1]+y[3])
    return x, y


def tangent(z, v, modulus):
    return all(dot(row, v) % modulus == 0 for row in rows(z))


def wedge(v, w):
    """Two coefficients after division of the alternating product by 1+2 omega."""
    a, b, c, d = v
    i, j, k, m = w
    constant = b*i-a*j
    mixed = d*i+b*k-c*j-a*m
    square = d*k-c*m
    return constant+square, mixed+2*square


def lattice(r, x, y, mod):
    """One lift and an integer basis for the common kernel modulo mod."""
    x0, y0, _ = coordinates(r)
    assert (x-x0) % mod == (y-y0) % mod == 0
    first, second = rows(r)
    for i, j in combinations(range(4), 2):
        det = first[i]*second[j]-first[j]*second[i]
        if det % 2:
            break
    inverse = pow(det, -1, mod)

    def solve(a, b):
        out = [0]*4
        out[i] = (second[j]*a-first[j]*b)*inverse % mod
        out[j] = (first[i]*b-second[i]*a)*inverse % mod
        return out

    origin = solve((x-x0)//mod, (y-y0)//mod)
    basis = []
    for col in range(4):
        if col in (i, j):
            vec = [0]*4
            vec[col] = mod
        else:
            vec = solve(-first[col], -second[col])
            vec[col] = 1
        basis.append(vec)
    return origin, basis


def round_coset(r, mod, basis, offset, stride):
    """Reduce an affine translate of stride times the tangent lattice around zero."""
    reduced = fmpz_mat(basis).lll()
    assert abs(reduced.det()) == mod**2
    vectors = [tuple(map(int, row)) for row in reduced.tolist()]
    assert all(tangent(r, vec, mod) for vec in vectors)
    perpendicular = []
    lengths = []
    for vec in vectors:
        current = list(vec)
        for u, square in zip(perpendicular, lengths):
            scale = F(dot(current, u), square)
            current = [a-scale*b for a, b in zip(current, u)]
        perpendicular.append(current)
        lengths.append(dot(current, current))
    assert all(2*b >= a for a, b in zip(lengths, lengths[1:]))
    result = list(offset)
    for vec, u, square in reversed(list(zip(vectors, perpendicular, lengths))):
        correction = round(F(dot(result, u), stride*square))
        result = [a-stride*correction*b for a, b in zip(result, vec)]
    return tuple(result), lengths


def completion(r, x, y, mod, height):
    """Candidate and certificate for the affine lift in the enclosing ball."""
    origin, basis = lattice(r, x, y, mod)
    offset = [a+mod*b for a, b in zip(r, origin)]
    result, lengths = round_coset(r, mod, basis, offset, mod)
    xx, yy, _ = coordinates(result)
    assert (xx-x) % mod**2 == (yy-y) % mod**2 == 0
    return result, min(lengths)*mod**2 > 8*height


def primitive(v):
    """Remove factors of sqrt(2) in the basis 1, omega, epsilon, epsilon*omega."""
    a, b, c, d = v
    value = 0
    while (a+c) % 2 == (b+d) % 2 == 0:
        a, b, c, d = (c-a)//2, (d-b)//2, (a+c)//2, (b+d)//2
        value += 1
    return (a, b, c, d), value


def real_multiple(u, a, b):
    """u * sqrt(-3) * (a + b sqrt(2))."""
    i, j, k, m = u
    i, j, k, m = i-2*j, 2*i-j, k-2*m, 2*k-m
    return ((a-b)*i+b*k, (a-b)*j+b*m, b*i+(a+b)*k, b*j+(a+b)*m)


def low_checks():
    stats = Counter()
    previous = None
    for mod in (4, 8, 16):
        good = set()
        lifts = Counter()
        for z in product(range(mod), repeat=4):
            x, y, norm = coordinates(z)
            if x % 4 == 1 and (norm+1) % (2*mod) == 0:
                good.add(z)
                lifts[tuple(i % (mod//2) for i in z)] += 1
        assert len(good) == 3*mod**3//4
        if previous:
            assert set(lifts) == previous and set(lifts.values()) == {8}
        previous = good
        for vector in ((1, 0, 0, 0), (1, 1, -1, 2), (1, 0, -1, 0),
                       (2, 2, 0, 2), (2, -2, 2, 2), (4, 0, 0, 0)):
            unit, value = primitive(vector)
            step = mod >> ((value+1)//2)
            if step < 2:
                continue
            expected = set()
            for a, b in product(range(step), repeat=2):
                z = real_multiple(unit, a, b)
                assert coordinates(z)[2] == 9*coordinates(unit)[2]*(a*a-2*b*b)**2
                assert tangent(z, unit, step)
                if (coordinates(z)[2]+1) % step == 0:
                    expected.add(tuple(i % step for i in z))
            assert len(expected) <= 16*step
            for r in good:
                active = tangent(r, vector, mod)
                predicted = tuple(i % step for i in r) in expected
                assert predicted == tangent(r, unit, step)
                assert not active or predicted
                stats["tests"] += 1
                stats["actual"] += active
                stats["coarse"] += predicted
    print("Complete low checks", dict(stats))


def fibers(k, h):
    t, mod = 1 << k, 1 << h
    bound = isqrt(4*t//3)
    pairs = [(a, b) for a, b in product(range(-bound, bound+1), repeat=2)
             if (a % 2 or b % 2) and a*a-a*b+b*b < t]
    groups = defaultdict(list)
    for first, second in product(pairs, repeat=2):
        z = first+second
        x, y, norm = coordinates(z)
        if not (t//4 <= y < t and y % 3 and x % 4 == 1):
            continue
        if (norm+1) % (2*mod**2) != mod**2:
            continue
        r = tuple(u % mod for u in z)
        groups[r, x % mod**2, y % mod**2].append(z)
    stats = Counter()
    for (r, x, y), points in groups.items():
        answer, certified = completion(r, x, y, mod, t)
        if certified:
            assert points == [answer]
        assert all(tangent(r, [(a-b)//mod for a, b in zip(z, points[0])], mod) for z in points)
        stats["points"] += len(points)
        stats["colliding"] += len(points) > 1
        stats["rounded to a hit"] += answer in points
        stats["certificates"] += certified
    print("Full shell k, h, fibers", k, h, len(groups), dict(stats))


def direction_checks():
    # Use a low class of norm 7 modulo 8 and two independent tangent directions.
    z = (-1, 0, 0, 1)
    u = real_multiple(z, 1, 0)
    v = real_multiple(z, 0, 1)
    assert wedge(u, v) == (0, 0)
    assert all(tangent(z, w, 1 << 20) for w in (u, v))
    size = max(map(abs, u+v))
    assert 8*size**2 < 1 << 20
    short = [w for w in product(range(-2, 3), repeat=4) if tangent(z, w, 8)]
    example = next((a, b) for a, b in combinations(short, 2) if any(wedge(a, b)))
    print("Short precision counterexample", example, wedge(*example))
    for a, b in combinations(short, 2):
        assert all(c % 8 == 0 for c in wedge(a, b))
    for l in (4, 6, 8):
        side = 1 << (l//2)
        seen = {}
        for w in product(range(side+1), repeat=4):
            address = tuple(dot(row, w) % (1 << l) for row in rows(z))
            if address in seen:
                diff = [a-b for a, b in zip(w, seen[address])]
                assert max(map(abs, diff)) <= side and tangent(z, diff, 1 << l)
                break
            seen[address] = w
        else:
            raise AssertionError(l)
    print("Alternating products", len(short)*(len(short)-1)//2, "pigeonhole cases", 3)


def planted():
    rng = Random(31971)
    for k, l in ((48, 14), (48, 21), (96, 42), (192, 84)):
        mod = 1 << l
        bound = 1 << (k//2)
        stats = Counter()
        while stats["cases"] < 32:
            z = tuple(rng.randrange(-bound, bound) for _ in range(4))
            x, y, _ = coordinates(z)
            if x % 4 != 1 or y % 2 or not y % 3 or not (bound**2//4 <= y < bound**2):
                continue
            r = tuple(i % mod for i in z)
            answer, certified = completion(r, x, y, mod, bound**2)
            assert not certified or answer == z
            stats["cases"] += 1
            stats["correct"] += answer == z
            stats["certified"] += certified
        print("Planted k, l", k, l, dict(stats))


def match_norm(r, mod, scale):
    """Match two coordinate pairs on the last bits of the absolute norm."""
    g = gradient(r)
    needed = (mod**2-1-coordinates(r)[2])//(2*mod)
    needed = (needed*(1+mod//2)) % mod
    values = range(-scale, scale)
    first = defaultdict(list)
    for a, b in product(values, repeat=2):
        first[(a*g[0]+b*g[1]) % mod].append((a, b))
    for c, d in product(values, repeat=2):
        for a, b in first.get((needed-c*g[2]-d*g[3]) % mod, ()):
            z = tuple(i+mod*j for i, j in zip(r, (a, b, c, d)))
            x, y, n = coordinates(z)
            assert n % (2*mod**2) == mod**2-1
            if y % 3 and (scale*mod)**2//4 <= y < (scale*mod)**2:
                return z
    return None


def progression():
    rng = Random(31972)
    for k, h in ((36, 14), (42, 16)):
        mod, height = 1 << h, 1 << k
        selected = set()
        stats = Counter()
        for _ in range(1000):
            r = [rng.randrange(mod) for _ in range(4)]
            x, y, _ = coordinates(r)
            if x % 4 != 1 or y % 2:
                continue
            pivot = next(i for i, g in enumerate(gradient(r)) if g % 2)
            for j in range(2, h):
                if (coordinates(r)[2]+1) % (1 << (j+2)):
                    r[pivot] ^= 1 << j
            assert (coordinates(r)[2]+1) % (2*mod) == 0
            stats["classes tried"] += 1
            z = match_norm(r, mod, 1 << (k//2-h))
            if z is None:
                continue
            x, y, n = coordinates(z)
            assert x % 4 == 1 and x % 3 and y % 2 == 0 and n % 3 == 1
            assert tuple(r) not in selected
            selected.add(tuple(r))
            answer, certified = completion(r, x % mod**2, y % mod**2, mod, height)
            assert not certified or answer == z
            stats["correct"] += answer == z
            stats["certified"] += certified
            if len(selected) == 16:
                break
        assert len(selected) == 16
        print("Full congruence k, h", k, h, dict(stats))


def symmetries(z, mod):
    a, b, c, d = z
    for start in (z, (a-b, -b, c-d, -d)):
        i, j, k, m = start
        for _ in range(3):
            yield tuple(x % mod for x in (i, j, k, m))
            i, j, k, m = -j, i-j, -m, k-m


def kernel_checks():
    for mod in (4, 8, 16):
        fibers = defaultdict(dict)
        primitive_owners = {}
        for z in product(range(mod), repeat=4):
            x, y, _ = coordinates(z)
            if x % 4 != 1 or y % 2:
                continue
            # Canonical modulo mod because the pivot pair is the first odd minor.
            _, basis = lattice(z, x, y, mod)
            graph = tuple(tuple(v) for v in basis if mod not in v)
            assert len(graph) == 2
            units = [v for v in graph if (v[0]+v[2]) % 2 or (v[1]+v[3]) % 2]
            assert units and all(tangent(z, v, mod) for v in units)
            for v in units:
                assert primitive_owners.setdefault(v, graph) == graph
            fibers[x % mod, y % mod][z] = graph
        same = 4 if mod == 4 else 8
        for by_tuple in fibers.values():
            assert len(by_tuple) == 3*mod**2//2
            assert set(Counter(by_tuple.values()).values()) == {same}
            orbits = Counter()
            for z in by_tuple:
                orbit = frozenset(by_tuple[v] for v in symmetries(z, mod))
                assert len(orbit) == 6
                orbits[orbit] += 1
            assert set(orbits.values()) == {6*same}
            assert len(orbits) == mod**2//(4*same)
        print("Kernel modulus, targets, tuples, equal, orbits/target",
              mod, len(fibers), sum(map(len, fibers.values())), same, len(orbits))


def prices():
    h = D_BITS//2
    for l in (h, K//3+64):
        radius_bits = K//2-l+4
        assert 3+2*radius_bits < l
        assert l-radius_bits-1 > 3
        exponent = 17 + 4*radius_bits-2*l
        all_calls = exponent + 1 + 29 + 12
        high = K-2*l-1+K-D_BITS
        print("l, radius bits, low mass exponent, plan exponent, hidden bits plus s",
              l, radius_bits, exponent, all_calls, high)
        assert all_calls < -300
    lo, hi, _ = envelope()
    scale = 10**9
    mass_lo = F(5, 36)*F(3141592653, scale)**2
    mass_hi = F(5, 36)*F(3141592654, scale)**2
    lower = 2*lo/((2*K+1)*F(693147181, scale)*mass_hi)
    upper = 2*hi/((2*K-128)*F(693147180, scale)*mass_lo)
    print("Retained prime fraction per integer contribution, rounded", float(lower), float(upper))
    assert K % 3 == 0 and K//3 % 2 == 0
    assert 3*(K//3-128)//2+32+3-K//2 == -157


if __name__ == "__main__":
    low_checks()
    fibers(6, 2)
    fibers(8, 3)
    direction_checks()
    planted()
    progression()
    kernel_checks()
    prices()
