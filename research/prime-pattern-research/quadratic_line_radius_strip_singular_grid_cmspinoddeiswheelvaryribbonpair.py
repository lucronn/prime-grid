"""Inverse of the reduced-pair coordinate, with exact comparisons on both signs."""

from collections import Counter
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonturn import (
    conic_points, fold, from_source, LABELS, less, multiply, norm, ordinary, rotated,
)
from theta_decode import Field, moments


def generator(m, h):
    """Shortest vector in x + h*y = 0 mod m with metric x²+6y²."""
    c, d = m, 0
    e, u = -h % m, 1
    while True:
        if norm(e, u) < norm(c, d):
            c, d, e, u = e, u, c, d
        dot = c*e+6*d*u
        size = norm(c, d)
        if 2*abs(dot) <= size:
            return c, d
        k = (2*dot+size)//(2*size)
        e, u = e-k*c, u-k*d


def nearest(n, h):
    value = (isqrt((64*n+8)*h*h)+4)//8
    return value if h >= 0 else -value


def divisors(n):
    for k in range(1, isqrt(n)+1):
        if n % k == 0:
            yield k
            if k*k != n:
                yield n//k


def solve(n, h, real, imag, stats, sign=1):
    product = h*h+6
    assert norm(real, imag) == n*product and real == nearest(n, h)
    low = product//gcd(product, real+h*imag)
    high = gcd(product, real-h*imag)
    assert high % low == 0
    width = high//low
    shared = gcd(product, n, real, imag)
    assert width == gcd(product, 6)*shared
    stats["ramified"] += gcd(product, 6) > 1
    stats["shared interval"] += width > gcd(product, 6)
    solutions = {}
    for multiplier in divisors(width):
        m = low*multiplier
        stats["allocations"] += 1
        c, d = generator(m, h)
        if norm(c, d) != m:
            continue
        assert gcd(c, d) == 1
        e, u = (c*h-6*d)//m, (d*h+c)//m
        assert c*u-d*e == 1 and norm(e, u)*m == product
        x, y = multiply((real, imag), multiply((c, d), (e, u)))
        if x % product or y % product:
            stats["nonintegral"] += 1
            continue
        z = x//product, y//product
        a, b = rotated(z, c, d)
        if sign*z[0] < 0 or b < 0:
            stats["wrong signs"] += 1
            continue
        assert b > 0 and norm(*z) == n
        # Strict |2(Th-real)| < Tm-a. Neither endpoint may tie.
        if not (less(n, 2*h, 2*real, m, a) and less(n, -2*h, -2*real, m, a)):
            stats["off center"] += 1
            continue
        if not less(n, m, a, norm(e, u), rotated(z, e, u)[0]):
            stats["not shortest"] += 1
            continue
        key = m, a, b, h % m
        assert key not in solutions
        solutions[key] = fold(z)
        stats["shared retained"] += width > gcd(product, 6)
        stats["negative V"] += imag < 0
        stats["negative h"] += h < 0
    stats["colliding keys"] += len(solutions) > 1
    assert len(solutions) <= sum(1 for _ in divisors(shared))
    return solutions


def census(n, stats):
    expected = {from_source(n, z): z for z in conic_points(n)}
    limit = isqrt(256*n)+1
    found = {}
    unique_only = 0
    raw = 0
    for h in range(-limit, limit+1):
        real = nearest(n, h)
        rem = n*(h*h+6)-real*real
        if rem < 0 or rem % 6:
            continue
        b = isqrt(rem//6)
        if 6*b*b != rem:
            continue
        for imag in ({b, -b} if b else (0,)):
            raw += 1
            solutions = solve(n, h, real, imag, stats)
            assert not found.keys() & solutions.keys()
            found.update(solutions)
            if gcd(h*h+6, n, real, imag) == 1:
                unique_only += len(solutions)
    stats["indices"] += 2*limit+1
    stats["mixed roots"] += raw
    stats["points"] += len(found)
    stats["raw parity errors"] += raw % 2 != ordinary(n)
    stats["skip shared errors"] += unique_only % 2 != ordinary(n)
    assert found == expected, (n, found, expected)
    assert len(found) % 2 == ordinary(n)
    return len(found) % 2


def examples():
    stats = Counter()
    for t, size in ((167, 1), (175, 2)):
        n = 49*norm(t, 1)
        answers = []
        for h in (335, 337, 349, 351):
            if h % 7 not in (1, 6):
                continue
            real = nearest(n, h)
            # From B=(U+hV)/m' at m=7, V is pinned for this h.
            imag, remainder = divmod(49*((h*h+6)//7)-real, h)
            if remainder or norm(real, imag) != n*(h*h+6):
                continue
            answers.extend(key for key in solve(n, h, real, imag, stats, -1)
                           if key[:3] == (7, 49*t, 49))
        assert len(answers) == size, (t, answers)
    collisions = (
        (21174223, 13754, 63289660, 4151, {(2093, 1673), (1373, 1793)}),
        (178591, 2778, 1173984, 133, {(85, 169), (229, 145)}),
        (10151407, 5452, 17370766, -3087, {(2491, 811)}),
    )
    for n, h, real, imag, expected in collisions:
        images = solve(n, h, real, imag, stats)
        assert set(images.values()) == expected
        for key, z in images.items():
            assert key == from_source(n, z)
        print("Collision", n, images)
    print("Extra controls", dict(stats))


if __name__ == "__main__":
    counts = Counter()
    for label in LABELS:
        census(label, counts)
    print("Small pairs", dict(counts))
    counts.clear()
    field = Field(28)
    for offset in (0, 2, 6):
        for scale in (1, 25):
            row = [scale*(96*(120+offset-17*i)+79) for i in range(8)]
            data = [i for i, label in enumerate(row) if census(label, counts)]
            truth = [i for i, label in enumerate(row) if ordinary(label)]
            assert moments(field, 2, data, 4) == moments(field, 2, truth, 4)
            counts["field sums"] += 4
    print("Affine pairs", dict(counts))
    examples()
