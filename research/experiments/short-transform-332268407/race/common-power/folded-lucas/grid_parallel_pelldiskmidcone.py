"""Test simultaneous rational isometries of the odd-pair quadratic progression."""

from itertools import combinations, combinations_with_replacement
from math import gcd, isqrt

from grid_parallel_pelldiskmidnine import SIZE, Q, label
from grid_parallel_pelldiskprune import least_root


def determinant(t, c, d, i, j):
    """Required square for a link between indices i and j with zz entry c/d."""
    u = 2 * t - 5 - 50 * i
    v = 2 * t - 5 - 50 * j
    return 8 * (
        (c * c - d * d) * (t * t - 5) ** 2
        + d * t * t * (2 * c * u * v - d * (u * u + v * v))
    )


def recover(t, c, d, square, size):
    """Read the sum and product of the two progression parameters by exact rounding."""
    q = t * t
    base = 8 * (c * c - d * d) * (q - 5) ** 2
    value, rem = divmod(square - base, 8 * d * q)
    if rem:
        return None
    high = 8 * (c - d) * q
    slope = 4 * (c - d) * t
    total = (2 * (high - value) + slope) // (2 * slope)
    product, rem = divmod(value - high + slope * total + d * total**2, 2 * (c + d))
    disc = total**2 - 4 * product
    if rem or disc < 0:
        return None
    gap = isqrt(disc)
    if gap**2 != disc:
        return None
    i, r = divmod(total - gap - 10, 100)
    j, s = divmod(total + gap - 10, 100)
    if r or s or not 0 <= i <= j < size:
        return None
    assert determinant(t, c, d, i, j) == square
    return i, j


def possible(q, c, d, size):
    """At most two root classes, with at most one possible unordered index pair."""
    t = 1 << (q // 2)
    height = abs(c)
    limit = 5 + 50 * (size - 1)
    assert q % 2 == 0 and height > d > 0 and gcd(c, d) == 1
    assert t > max((1 << 16) * height**3 * limit, 2 * height * limit**2)
    leading = 8 * (c - d) * (c + 9 * d)
    delta = 8 * (c * c - d * d)
    if leading < 0 or isqrt(delta) ** 2 == delta:
        return set()
    valuation = (delta & -delta).bit_length() - 1
    odd = delta >> valuation
    if valuation % 2 or odd % 8 != 1:
        return set()
    factor = 1 << (valuation // 2)
    assert factor * factor <= 32 * height
    root = factor * int(least_root(25 * odd, q + 3 - valuation))
    period = 4 * t * t // factor
    center = isqrt(leading * t**4)
    hits = set()
    for base in (root, -root):
        w = base + period * ((center - base + period // 2) // period)
        assert (w * w - 25 * delta) % (8 * t * t) == 0
        pair = recover(t, c, d, w * w, size)
        if pair is not None:
            hits.add(pair)
    assert len(hits) <= 1
    return hits


def reduced():
    # All unrestricted pairs are checked here, even when no odd points exist.
    sizes = (12, 16)
    matrices = tested = squares = 0
    for q, size in zip((94, 102), sizes, strict=True):
        t = 1 << (q // 2)
        for c in range(-32, 33):
            for d in range(1, abs(c)):
                if gcd(c, d) != 1:
                    continue
                expected = set()
                for i, j in combinations_with_replacement(range(size), 2):
                    value = determinant(t, c, d, i, j)
                    assert recover(t, c, d, value, size) == (i, j)
                    tested += 1
                    if value >= 0 and isqrt(value) ** 2 == value:
                        expected.add((i, j))
                        squares += 1
                assert possible(q, c, d, size) == expected
                matrices += 1
    print("Ratios, index pairs, square hits", matrices, tested, squares)


def reflections():
    """Construct genuine rational reflections from positive points at smaller q."""
    t = 1 << 7
    points = []
    for j in range(7):
        n = label(t, j)
        z = t * (2 * t - 5 - 50 * j)
        for y in range(1, isqrt(n // 8) + 1, 2):
            x = isqrt(n - 8 * y * y)
            if x * x + 8 * y * y == n:
                points.append((j, 5 * x, 5 * y, z))
    links = 0
    for (i, x, y, z), (j, u, v, w) in combinations(points, 2):
        if i == j:
            continue
        dx, dy, dz = x - u, y - v, z - w
        norm = dx * dx + 8 * dy * dy - dz * dz
        if not norm:
            continue
        assert 2 * (x * dx + 8 * y * dy - z * dz) == norm
        a, b, c = -2 * dx * dz, -16 * dy * dz, norm + 2 * dz * dz
        assert a * x + b * y + c * z == norm * w
        common = gcd(c, norm)
        assert (b * x - 8 * a * y) % common == 0
        value = determinant(t, c // common, norm // common, i, j)
        assert value == ((b * x - 8 * a * y) // common) ** 2
        links += 1
    assert links > 0
    print("Actual cone points and rational links", len(points), links)


def prize():
    height_bits = 27_682_717
    length_bits = (5 + 50 * (SIZE - 1)).bit_length()
    assert Q // 2 > 16 + 3 * height_bits + length_bits
    assert Q // 2 > 1 + height_bits + 2 * length_bits
    print(
        "Exponent of t, log2 height allowed, progression parameter bits",
        Q // 2,
        height_bits,
        length_bits,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    reflections()
    reduced()
    prize()
