"""Odd Hamilton fractions for the original four-square determinant problem."""

from collections import Counter, defaultdict
from itertools import product
from time import process_time

from quadratic_gaussian import bilinear
from quadratic_neighbors import star, two_squares
from quadratic_reverse import norm
from quadratic_single_bounds import N


def mul(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def rotate(p, vector):
    return mul(mul(star(p), vector), p)


def four_squares(rows, n):
    for j in range(n+1):
        for p, q in product(rows.get(j, ()), rows.get(n-j, ())):
            yield p+q


def oriented(point):
    a, b, c, d = point
    return a % 4 == 1 and c % 4 == 2 and (b+d) % 8 == 2


def center(x, modulus):
    return (x+modulus//2) % modulus-modulus//2


def centered_point(point, scale, modulus):
    return tuple(center(x*scale, modulus) for x in point)


def direct_fiber(t):
    """Direct residue enumeration independent of quaternion multiplication."""
    by_norm = defaultdict(list)
    for p in product(range(-t//2, t//2), repeat=2):
        by_norm[norm(p) % (2*t)].append(p)
    return {v+w for n, rows in by_norm.items()
            for v, w in product(rows, by_norm.get(2*t-1-n, ()))}


def fractions(t, counts):
    rows = two_squares(t)
    units = list(four_squares(rows, 1))
    for u in range(1, t//2, 2):
        small = [a for a in four_squares(rows, u) if a == min(mul(a, g) for g in units)]
        large = list(four_squares(rows, t-u))
        counts["canonical pairs"] += len(small)*len(large)
        for a in small:
            for b in large:
                yield u, a, b


def residue_replay(t):
    fixed = 1+t//2
    target = direct_fiber(t)
    counts = Counter()
    if t >= 8:
        assert len(target) == t**3//2
    heights = Counter()
    canonical = Counter()
    for u, a, b in fractions(t, counts):
        c = mul(b, star(a))
        assert norm(c) == u*(t-u)
        raw = centered_point(c, pow(u, -1, t), t)
        assert (norm(raw)+1) % (2*t) == t
        point = centered_point(raw, fixed, t)
        if t == 4:
            assert point not in target
            counts["failed flips at four"] += 1
            continue
        target.remove(point)
        assert centered_point(point, fixed*u, t) == c
        assert all((x-y) % t == 0 for x, y in zip(mul(raw, a), b))
        z = bilinear(point)
        heights[z % t] += 1
        if z % 8 == 0 and oriented(point):
            canonical[z % t] += 1
        left = rotate(b, (0, 1, 0, 1))
        right = rotate(a, (0, 0, 1, 0))
        dot = sum(x*y for x, y in zip(left, right))
        assert dot == 2*bilinear(c)
        assert (dot-2*u*u*z) % (2*t) == 0
        # Complementary norms give one more right-unit orbit for this raw value.
        # For all odd denominators a centered numerator specifies both factors.
        hits = []
        for v in range(1, t, 2):
            numerator = centered_point(raw, v, t)
            if norm(numerator) == v*(t-v):
                hits.append(v)
        assert hits == [u, t-u]
        counts["denominators checked"] += t//2
        counts["raw D preserved"] += (bilinear(raw)-z) % t == 0
    if t >= 8:
        assert not target
        assert heights == {z: t*t for z in range(0, t, 2)}
        assert canonical == {z: t*t//16 for z in range(0, t, 8)}
    print("Residue replay", t, dict(counts))


def exact_replay(t):
    limit = t*t//4
    rows = two_squares(limit)
    reference = Counter()
    counts = Counter()
    for n in range(2*t-1, limit, 2*t):
        for point in four_squares(rows, n):
            z = bilinear(point)
            counts["four squares"] += 1
            if z % 8 == 0:
                reference[n, z] += 1
    actual = Counter()
    for u, a, b in fractions(t, counts):
        c = mul(b, star(a))
        scale = (1+t//2)*pow(u, -1, t)
        point = centered_point(c, scale, t)
        if not oriented(point) or bilinear(c) % 8:
            continue
        counts["low D survivors"] += 1
        n = norm(point)
        if n >= limit:
            continue
        assert (n+1) % (2*t) == 0
        z = bilinear(point)
        actual[n, z] += 1
        for p in (3, 5, 7, 11):
            if u % p:
                counts["odd predictions"] += 1
                counts["wrong odd predictions"] += (bilinear(c)-u*u*z) % p != 0
    assert counts["low D survivors"] == t**3//128
    assert reference == {pair: 16*count for pair, count in actual.items()}
    assert counts["wrong odd predictions"]
    print("Centered lifts", t, dict(counts), "labels", len(actual), "outputs", sum(actual.values()))


if __name__ == "__main__":
    start = process_time()
    for t in (4, 8, 16, 32):
        residue_replay(t)
    for t in (16, 32, 64):
        exact_replay(t)
    print("Target input bits, canonical count exponent at one D residue", N//4+1, N-2)
    print("Fraction CPU", process_time()-start)

