"""Finite checks of unary identities, clipped recurrences and shell rotations."""

from collections import Counter, defaultdict
from functools import cache
from math import isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalpull import (
    Splits, dilate, grid, indices, multiply, norms, positive_pairs, trunc, unary, unit_inverse,
)


def divisors(n):
    for i in range(1, isqrt(n)+1):
        if n % i == 0:
            yield i
            if i*i != n:
                yield n//i


def selected(v, m, c):
    return v % m in (c, m-c)


def divisor_tests(m, c, stats):
    for p in (3, 5, 7):
        base, e = c, m//2
        while base % p == 0:
            base //= p
            e += 1
        hits = sum(selected(v*p**j, m, c) for j in range(e+1) for v in divisors(base))
        assert hits % 2
        stats["power"] += 1
    for n in range(c, c*(m-1), m):
        assert [v for v in divisors(n) if selected(v, m, c)] == [n]
        stats["progression"] += 1
    for p in range(3, 98, 2):
        if c % p == 0 or len(list(divisors(p))) != 2:
            continue
        if any(selected(p*v, m, c) for v in divisors(c)):
            continue
        assert [v for v in divisors(p*c) if selected(v, m, c)] == [c]
        stats["avoiding prime"] += 1


def extract(poly, step, offset):
    return sum(1 << (n//step) for n in indices(poly) if n % step == offset)


def check_units():
    stats = Counter()
    n = 1024
    phi = unary(4, 1, n)
    euler = sum(1 << (i*(3*i-1)//2) for i in range(-n, n+1) if i*(3*i-1)//2 <= n)
    assert multiply(euler, dilate(euler, 2, n), n) == phi
    mask = sum(1 << i for i in (0, 4, 12, 28, 36, 112))
    odd = sum(1 << i for i in range(1, n+1, 2))
    ladder = Splits(False)
    literal = Splits(True)
    for m in (4, 8, 16, 32, 64, 128):
        for a in range(1, m//2, 2):
            c = m//2-a
            h = unary(m, a, n)
            inverse = unit_inverse(h, n)
            assert multiply(inverse, h, n) == 1
            derivative = multiply(h & odd, inverse, n)
            far = dilate(unary(2*m, m-a, n//2), 2, n-c) << c
            assert derivative == multiply(far, inverse, n)
            lambert = 0
            for residue in (c, m-c):
                for v in range(residue, n+1, m):
                    for k in range(v, n+1, v):
                        lambert ^= 1 << k
                if residue == c:
                    stats["missing sign"] += (derivative ^ lambert).bit_count()
            assert derivative == lambert
            assert derivative == ladder.read("root", m, a, n-c) << c
            assert derivative == literal.read("root", m, a, n-c) << c
            lower = unary(m//2, abs(m//4-a), n)
            assert multiply(h, unary(m, c, n), n) == multiply(lower, dilate(phi, m//2, n), n)
            pooled = multiply(mask, inverse, n)
            for parity in range(2):
                length = (n-parity)//2
                assert multiply(h, extract(pooled, 2, parity), length) == multiply(
                    extract(mask, 2, 0), extract(h, 2, parity), length)
                stats["parity"] += 1
            if m == 4:
                for j in range(4):
                    length = (n-j)//4
                    assert multiply(euler, extract(pooled, 4, j), length) == multiply(
                        extract(mask, 4, 0), extract(euler, 4, j), length)
                    stats["Euler"] += 1
            for child in (a, m-a):
                left = ladder.read("z", 2*m, child, n)
                right = ladder.read("y", 2*m, child, n)
                assert left == literal.read("z", 2*m, child, n)
                assert right == literal.read("z", 2*m, m-child, n)
                stats["swapped child"] += (left ^ right).bit_count()
                stats["children"] += 1
            divisor_tests(m, c, stats)
            stats["parents"] += 1
    print("Units", dict(stats))


@cache
def marked(n):
    assert n % 24 == 7
    pairs = len(positive_pairs(n, 1, 6)) % 2
    assert pairs == len(list(divisors(n)))//2 % 2
    return pairs


def clipped():
    stats = Counter()
    for d in (16, 32, 64):
        _, rows = grid(d)
        for n in norms(rows):
            assert (n-7)//8 % 2
            first, other = [sum(marked(n-scale*i*i) for i in range(1, isqrt(n//scale)+1)) % 2
                            for scale in (24, 48)]
            assert first ^ other == marked(n)
            stats["slots"] += 1
            stats["omitted 48"] += other
    stats["distinct arguments"] = marked.cache_info().currsize
    print("Clipped", dict(stats))


def isolated_windows():
    # Choose one small square witness per class using both signs of the root.
    # Add masks whose other terms start after the largest possible witness.
    stats = Counter()
    for step in (2, 4, 8, 16, 32, 64):
        n = 32*step*step
        roots = {}
        for a in range(1, 2*step, 2):
            j = (7*a*a-7)//8 % step
            roots[j] = next(abs(b) for b in (a, a-4*step, a+4*step) if b % 3 and b % 7)
        assert len(roots) == step
        pairs = multiply(unary(4, 1, n), dilate(unary(4, 1, n//6), 6, n), n)
        inv = unit_inverse(unary(4, 1, step-1), step-1)
        for j, u in roots.items():
            v = (7*u*u-7)//8
            assert u < 6*step and v % step == j and v+step < n
            assert (pairs >> v) & 1 and marked(7*u*u)
            first = next(k for k in range(j, v+1, step) if (pairs >> k) & 1)
            shifted = pairs ^ (pairs << n) ^ (pairs << (n+step))
            window = trunc(shifted >> first, step-1)
            assert window & 1
            projected = sum(1 << i for i in indices(window) if i % step == 0)
            assert multiply(projected, inv, step-1) == inv
            stats["classes"] += 1
            stats["later witnesses"] += first < v
            stats["inverse ones"] += inv.bit_count()
    print("Windows", dict(stats))


def rotate(t, z):
    eps = 1 if (t-z) % 4 == 2 else -1
    u, v = (t+3*eps*z)//2, (t-eps*z)//2
    return u if u % 4 == 1 else -u, abs(v)


def mixed_rows():
    for q in range(1, 13):
        for a in range(1-q, q):
            j = 3*(q*q-a*a)
            for b in range(-isqrt(j//6), isqrt(j//6)+1):
                c = isqrt(j-6*b*b)
                if c*c+6*b*b == j:
                    for sign in (1, -1) if c else (1,):
                        yield q, a, b, sign*c, j


def check_shell():
    stats = Counter()
    rows = list(mixed_rows())
    stats["mixed rows"] = len(rows)
    square = defaultdict(set)
    assert rotate(-3, 9) == (-15, 3) and rotate(1, 3) == (5, 1)
    for h in range(1, 130, 2):
        points = {(r, t, z) for t in range(-h, h+1) if t % 4 == 1
                  for r, z in positive_pairs(h*h-2*t*t, 1, 6) if r % 3}
        fixed = 0
        for r, t, z in points:
            u, v = rotate(t, z)
            assert (r, u, v) in points and rotate(u, v) == (t, z)
            assert ((u, v) == (t, z)) == (abs(t) in (z, 3*z))
            fixed += (u, v) == (t, z)
            stats["center cut"] += 2*abs(t) < h <= 2*abs(u)
            for stride in (12, 24):
                stats["step "+str(stride)] += t != u and (t-u) % stride == 0
            if h > 41:
                continue
            for q, a, b, c, j in rows:
                top = a*t+b*r+c*z
                if top % q:
                    continue
                delta = top//q-t
                l = (q-a)*t+q*delta
                y = 6*b*z-c*r
                f = 2*j*t*t+6*l*l
                assert l == b*r+c*z and j*h*h-y*y == f
                assert (j*r, j*z) == (6*b*l-c*y, c*l+b*y)
                stats["integral returns"] += 1
                stats["wrong sign"] += j*h*h+y*y != f
                if isqrt(j)**2 == j:
                    square[j, f].add((h, y))
        binary = sum(r % 3 != 0 for scale in (8, 24) for r, z in positive_pairs(h*h, 1, scale))
        assert fixed == binary and fixed % 2 == len(points) % 2
        stats["points"] += len(points)
        stats["fixed"] += fixed
        stats["heights"] += 1
    for (j, f), pairs in square.items():
        values = {isqrt(j)*h-y for h, y in pairs}
        assert len(values) == len(pairs) and all(f % v == 0 for v in values)
        stats["square groups"] += 1
    print("Orbit", dict(stats))


if __name__ == "__main__":
    check_units()
    clipped()
    isolated_windows()
    check_shell()
