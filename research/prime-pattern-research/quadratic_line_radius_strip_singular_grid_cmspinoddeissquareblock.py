"""Exact carries, affine partitions and parity lower bounds for a lifted block."""

from collections import Counter
from itertools import product
from math import isqrt
from random import Random

from quadratic_line_radius_strip_singular_grid_cmspinoddeistoggle import mul
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole import K, coordinates


def square(z, modulus):
    x, y = z
    return 3*(x*x+2*y*y) % modulus, 6*x*y % modulus


def normalized(m, z, w):
    # Real coordinates z,w in 1,sqrt(2). Ring output in 1,omega,epsilon,epsilon*omega.
    x, y = z
    a, b = w
    return (1+m*(x-y), 2*m*(x-y)+m*m*(a-b), m*y, 2*m*y+m*m*b)


def plants(d):
    found = {}
    for g in product(range(-8, 9), repeat=4):
        x, y, norm = coordinates(g)
        if x % 4 == 1 and y % 2 == 0 and y % 3 and (norm+1) % (2 << d) == 1 << d:
            found.setdefault(x > 0, g)
            if len(found) == 2:
                return tuple(found.values())
    raise AssertionError(d)


def chart(l, b):
    m, n = 1 << l, 1 << b
    modulus = m*m*n
    stats = Counter()
    rng = Random(32200+l+b)
    for g in plants(2*l+b):
        x, y, _ = coordinates(g)
        observed = set()
        span = m*n if l <= 2 else n
        for i, j in product(range(span), repeat=2):
            z = (i, j) if span > n else (i+n*rng.randrange(m), j+n*rng.randrange(m))
            target = square(z, n)
            for w in product(range(n), repeat=2):
                point = mul(g, normalized(m, z, w))
                xx, yy, _ = coordinates(point)
                assert (xx-x) % (m*m) == (yy-y) % (m*m) == 0
                assert all((u-v) % m == 0 for u, v in zip(point, g))
                yes = (xx-x) % modulus == (yy-y) % modulus == 0
                assert yes == (w == target)
                if span > n:
                    observed.add(tuple(a % modulus for a in point))
                stats["classes"] += 1
                stats["accepted"] += yes
        if span > n:
            assert len(observed) == m*m*n**4
    print("Signed charts", l, b, dict(stats))


def valuation(z, limit):
    a, b = z
    va = (a & -a).bit_length()-1 if a else limit
    vb = (b & -b).bit_length()-1 if b else limit
    return min(2*va, 2*vb+1, limit)


def partition(b):
    n = 1 << b
    rows = Counter()
    for z in product(range(n), repeat=2):
        q = square(z, n)
        twice = square((2*z[0], 2*z[1]), n)
        valid = all((v-2*u) % n == 0 for u, v in zip(q, twice))
        assert valid == (valuation(z, 2*b) >= b-1)
        rows[valid] += 1
    assert rows[True] == 2*n
    for parity in (0, 1):
        x = 1 << (b//2)
        y = 1 << ((b-1)//2)
        left, right = ((x, 0), (parity*x, y))
        assert all((i+j-k) % n == 0 for i, j, k in zip(
            square(left, n), square(right, n), square((x+parity*x, y), n)))
    return rows[True]


def incidence(t):
    n = 1 << t
    points = [(x, y, *square((x, y), n)) for x, y in product(range(n), repeat=2)]
    vector_max = scalar_max = 0
    for a, b, c, d in product(range(n), repeat=4):
        hits = Counter(((u-a*x-b*y) % n, (v-c*x-d*y) % n) for x, y, u, v in points)
        peak = max(hits.values())
        vector_max = max(vector_max, peak)
        assert peak <= 2*n
        if not (a | b | c | d) % 2:
            continue
        values = Counter((a*x+b*y+c*u+d*v) % n for x, y, u, v in points)
        peak = max(values.values())
        scalar_max = max(scalar_max, peak)
        assert (peak-n)**2 <= 2*t*t*n*n
    assert vector_max == 2*n
    z = [(x, y) for x, y, _, _ in points]
    total = sum(1 << min(valuation(d, 2*t)+2, 2*t) for d in z)
    assert total == 4*t*n*n
    print("Precision, affine and scalar max, kernel sum", t, vector_max, scalar_max, total)


def subgroups(n):
    vectors = list(product(range(n), repeat=2))
    return {frozenset(((a*i+b*j) % n, (a*k+b*l) % n)
                      for a, b in vectors)
            for (i, k), (j, l) in product(vectors, repeat=2)}


def projected_fibers():
    n = 4
    groups = subgroups(n)
    stats = Counter()
    for vertical in groups:
        fiber = Counter((i % 2, j % 2) for i, j in vertical)
        assert all(count % 2 == (len(vertical) == 1) for count in fiber.values())
        for domain in groups:
            for dx, dy in product(range(n), repeat=2):
                values = Counter()
                for i, j in domain:
                    x, y = (i+dx) % n, (j+dy) % n
                    u, v = square((x, y), n)
                    for s, t in vertical:
                        values[(u-x-2*y-s) % 2, (v-3*x+y-t) % 2] += 1
                if len(vertical) > 1:
                    assert all(v % 2 == 0 for v in values.values())
                stats["domains and translations"] += 1
    print("Subgroups and projections", len(groups), dict(stats))


def physical_patch(l, b, k, odd):
    m, n = 1 << l, 1 << b
    modulus = m*m*n
    height = 1 << k
    anchor = 3 << (k//2-2)
    residue = (1, 0, 0, 0)
    stats = Counter()
    for g in plants(2*l+b):
        x, y, _ = coordinates(g)
        target_y = y + height//2
        if target_y % 3 == 0:
            target_y += modulus
        assert (2*target_y**2-x*x+1) % (2*modulus) == modulus
        for z in product(range(n), repeat=2):
            a, c = square(z, n)
            pair = []
            for extra in (0, n//2):
                raw = mul(g, normalized(m, z, (a+extra, c)))
                lift = []
                for u, v, goal in zip(raw, residue, (anchor, 0, 0, 0)):
                    u += modulus*((v-u)*pow(modulus, -1, odd) % odd)
                    period = modulus*odd
                    lift.append(u+period*((goal-u+period//2)//period))
                xx, yy, _ = coordinates(lift)
                assert height//4 <= yy < height and yy % 3
                assert all((u-v) % odd == 0 for u, v in zip(lift, residue))
                assert (xx-x) % m**2 == (yy-target_y) % m**2 == 0
                assert ((xx-x) % modulus == (yy-target_y) % modulus == 0) == (extra == 0)
                pair.append(lift)
            stride = odd*m*(n//2)
            difference = [u-v for u, v in zip(*pair)]
            assert all(d % stride == 0 for d in difference)
            direction = [d//stride for d in difference]
            # Test homogeneity by the difference of the two quadratic forms.
            shifted = [u+v for u, v in zip(g, direction)]
            assert all((p-q-r) % m == 0 for p, q, r in zip(
                coordinates(shifted)[:2], coordinates(g)[:2], coordinates(direction)[:2]))
            stats["pairs"] += 1
    print("Annulus pairs", l, b, k, odd, dict(stats))


def prices():
    for gap, b, odd_bits in ((128, 128, 16), (131072, 65000, 131072)):
        l = K//3-gap
        assert b <= l and 2*l+b < K-24
        radius = 2+odd_bits+2*l+b-(l//2-32)-K//2
        assert radius < -5
        # 1+sqrt(2)*t < 1+(3/2)*t. Bound the number of required tests below.
        t = b-1
        bits = t-(3*t//2+1).bit_length()
        assert bits > 75
        print("Gap, target bits, radius exponent, real-shell lower exponent", gap, b, radius, bits)
    assert 2*((K//3+64)-(K//3-128)) == 384


if __name__ == "__main__":
    for l, b in ((2, 1), (2, 2), (3, 2), (3, 3), (4, 3)):
        chart(l, b)
    print("Maximal affine sizes", [partition(b) for b in range(1, 8)])
    for t in (1, 2, 3):
        incidence(t)
    projected_fibers()
    physical_patch(2, 2, 32, 15)
    physical_patch(3, 3, 44, 105)
    prices()
