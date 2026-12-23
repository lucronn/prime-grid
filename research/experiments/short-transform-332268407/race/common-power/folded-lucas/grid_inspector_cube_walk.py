"""Check the two walks and the empty classes of the h-period conic."""

import resource
from itertools import product
from math import gcd, isqrt

from grid_inspector_cube_directions import direction
from grid_inspector_cube_periods import CONTROL, LAST
from grid_inspector_union import ARCHIVE, VARIABLE, fixed

HEIGHT_BITS = 13_841_365


def g(u):
    return 4 * u * u + u


def walks(n):
    a, b = n // 4, n // 8
    first, second = [], []
    for j in range(b):
        first.extend((-a - j, j, a - j, -2 * a + j))
    first.extend((-a - b, b))
    for j in range(b - 1):
        second.extend((-b - j, 3 * b + j, 3 * b - 1 - j, -b + 1 + j))
    second.extend((1 - a, 2 * a - 1))
    square = [n - 1]
    for j in range(2, n - 2, 2):
        square.extend((j, n - 1 - j))
    square.append(n - 2)
    return first, second, square


def walk_points(n):
    m, h = n - 1, n + 1
    left, right, square = walks(n)
    assert sorted(left + right) == list(range(-n // 2, n // 2))
    assert sorted(square) == list(range(2, n))
    for path, periods, f in (
        (left, (m, h), g),
        (right, (h, m), g),
        (square, (h, m), lambda x: x * x),
    ):
        for j in range(1, len(path)):
            assert (f(path[j]) - f(path[j - 1])) % periods[(j - 1) % 2] == 0
    table = {g(u): u for u in left + right}
    result = {(1, 4 * n)}
    for v in square:
        u = table.get((1 - v * v) % (m * h))
        if u is not None:
            result.add((8 * u + 1, 4 * v))
    return result


def lifted(t, s):
    """Lift a unit h-coordinate to the normalized box, regardless of m."""
    n = t * t
    h = n + 1
    other = 17 * pow(s, -1, h) % h
    x = (s + other) * pow(2, -1, h) % h
    y = (s - other) * pow(2 * t, -1, h) % h
    u = (x - 1) * pow(8, -1, h) % h
    v = y * pow(4, -1, h) % h
    if u == n // 2 or not v:
        return None
    if u > n // 2:
        u -= h
    return 8 * u + 1, 4 * v


def exactly_on_circle(t, point):
    if point is None:
        return False
    x, y = point
    return x * x + y * y == 1 + 16 * t**4


def small_checks():
    classes = skipped = count = points = 0
    for t in range(4, 113, 4):
        n = t * t
        h = n + 1
        expected = set()
        for v in range(1, n + 1):
            x2 = 1 + 16 * (n * n - v * v)
            x = isqrt(x2)
            if x * x == x2:
                expected.add((x if x % 8 == 1 else -x, 4 * v))
        assert walk_points(n) == expected
        points += len(expected)
        if h % 17 == 0:
            continue
        actual = set()
        for s in range(1, h):
            if gcd(s, h) != 1:
                continue
            classes += 1
            point = lifted(t, s)
            if point is None:
                skipped += 1
                continue
            x, y = point
            assert (x + t * y) % h == s
            assert (x * x + y * y) % h == 17 % h
            if exactly_on_circle(t, point):
                actual.add(point)
        assert actual == expected
        count += 1
    print(
        "Walk radii, points, split radii, classes, missing",
        28,
        points,
        count,
        classes,
        skipped,
    )


def rotations(t, a, b, c):
    """All possible exact hits when a²+b²=17c²."""
    if a * a + b * b != 17 * c * c:
        return set()
    answer = set()
    for sign in (-1, 1):
        # (a+ib)(1+sign*4i)(1+sign*4it²)/(17c)
        r, s = a - sign * 4 * b, b + sign * 4 * a
        x, rx = divmod(r - sign * 4 * t * t * s, 17 * c)
        y, ry = divmod(s + sign * 4 * t * t * r, 17 * c)
        if not rx and not ry and x % 8 == 1 and y > 0 and y % 4 == 0:
            answer.add((x, y))
    return answer


def short_directions(height):
    """Generate the primitive rational points on a²+b²=17c²."""
    bound = isqrt(34 * height)
    for j in range(bound + 1):
        for k in range(-bound, bound + 1):
            if (j == 0 and k != 1) or gcd(j, k) != 1:
                continue
            d, e, c = j * j - k * k, 2 * j * k, j * j + k * k
            a, b = d + 4 * e, e - 4 * d
            scale = gcd(a, b, c)
            if max(abs(a), abs(b), c) <= scale * height:
                yield a // scale, b // scale, c // scale


def direction_check():
    height = 169
    expected = set()
    for c in range(1, height + 1):
        for a in range(-height, height + 1):
            b2 = 17 * c * c - a * a
            if b2 > 0:
                b = isqrt(b2)
                if b * b == b2 and b <= height and gcd(a, b, c) == 1:
                    expected.update(((a, b, c), (a, -b, c)))
    got = list(short_directions(height))
    assert set(got) == expected and len(got) == len(expected)
    assert (169, 4, 41) in got
    print("Primitive norm directions through", height, len(got))


def short_cases():
    cases = empty = hits = 0
    height = 6
    for t in (2**32, 2**36, 2**44, 2**56, 2**60):
        h = t * t + 1
        assert t > 4096 * height**6 and h % 17 != 0
        for a, b in product(range(-height, height + 1), repeat=2):
            for c in range(1, height + 1):
                if gcd(c, h) != 1 or gcd(a + t * b, h) != 1:
                    continue
                point = lifted(t, (a + t * b) * pow(c, -1, h) % h)
                got = {point} if exactly_on_circle(t, point) else set()
                assert got == rotations(t, a, b, c)
                cases += 1
                empty += a * a + b * b != 17 * c * c
                hits += bool(got)
    # Make the nontrivial 41-denominator rotation integral.
    t = 4 * (41 * 2**52 + 12)
    h = t * t + 1
    assert t > 4096 * 169**6 and t % 41 == 7
    assert h % 17 and gcd(h, 41) == 1
    point = lifted(t, (169 + 4 * t) * pow(41, -1, h) % h)
    assert point != (1, 4 * t * t) and exactly_on_circle(t, point)
    assert {point} == rotations(t, 169, 4, 41)
    print(
        "Short triples, excluded by norm, hits, integral rotation",
        cases,
        empty,
        hits,
        41,
    )


def full_size():
    assert sum(ARCHIVE) == 83_048_202
    assert len(ARCHIVE) < 2 ** (min(ARCHIVE) - 1)
    assert fixed(17) == 14 and all(r % 17 == 1 for r in VARIABLE)
    assert (1 + (4 * fixed(17)) ** 2) % 17 == 9
    assert 6 * HEIGHT_BITS + 12 < sum(ARCHIVE) + 1
    assert 17**2 < 4096 and 2 * 17 * 25 + (25**2 + 2 * 17 * 27 + 32 * 16) < 4096
    # Divisor bound from grid_inspector_cube_joint applies to c*h.
    assert 166_218_459 + HEIGHT_BITS < 332_436_925
    assert 166_218_459 + HEIGHT_BITS + 1 < 2**28
    assert HEIGHT_BITS - 29 > 13_696_000 + 1
    assert 3 * HEIGHT_BITS - 60 > 13_696_000 + 2
    assert 166_096_407 - 29 - (3 * HEIGHT_BITS + 3) == 124_572_280
    print(
        "Excluded class exponent, upper exponent",
        3 * HEIGHT_BITS - 60,
        3 * HEIGHT_BITS + 3,
    )

    p = LAST
    t_mod = 4 * fixed(p) % p
    for i, r in enumerate(VARIABLE):
        if CONTROL >> i & 1:
            t_mod = t_mod * r % p
    n_mod = t_mod**2 % p
    assert (16 * n_mod**2 + 1) % p == 0 and (n_mod + 1) % p
    d, e = direction(p)
    sign = 1 if d > 0 else -1
    if (d - 4 * sign * n_mod * e) % p:
        e = -e
    assert (d - 4 * sign * n_mod * e) % p == (e + 4 * sign * n_mod * d) % p == 0
    assert (d - p) % 8 == 0 and e % 4 == 0
    a, b = d + sign * 4 * e, e - sign * 4 * d
    assert a * a + b * b == 17 * p * p
    print(
        "Actual address, t mod p, d, e, sign, a, b, c",
        CONTROL,
        t_mod,
        d,
        e,
        sign,
        a,
        b,
        p,
    )


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (4, 5))
    small_checks()
    direction_check()
    short_cases()
    full_size()
