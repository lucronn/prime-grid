"""Reduced wheel checks for displaced norm points and curved residue graphs."""

from collections import Counter, defaultdict
from itertools import permutations, product
from math import gcd

from prime_norm_wheel_mixed import coarse_examples
from prime_norm_wheel_sampler import norm, ranks


def valuation(value):
    assert value
    return (value & -value).bit_length() - 1


def exact(value, divisor):
    quotient, remainder = divmod(value, divisor)
    assert not remainder
    return quotient


def graph_box(x, y, step, target, span, modulus, stats):
    """Return offsets by a quadratic graph and by its affine restrictions."""
    half = step // 2
    rhs = exact(target - norm(x, y), 2 * step)
    low = rhs * pow(3 * y, -1, 4) % 4
    y += step * low
    a, b = x, 3 * y
    c = exact(target - norm(x, y), 8 * step)
    dx, dy = gcd(b, modulus), gcd(a, modulus)
    assert gcd(dx, dy) == 1 and half * half % modulus == 0
    ux = c * pow(a, -1, dx) % dx
    vy = c * pow(b, -1, dy) % dy
    reduced = exact(modulus, dx * dy)
    gamma = exact(half, dx * dy)
    aa = exact(a + 2 * half * ux, dy)
    bb = exact(b + 24 * half * vy, dx)
    cc = exact(c - a * ux - b * vy - half * (ux**2 + 12 * vy**2), dx * dy)
    assert gcd(aa * bb, reduced) == 1
    inv = pow(bb, -1, reduced)

    def graph(i):
        t = (cc - aa * i) * inv % reduced
        return (t - gamma * inv * (dx**2 * i**2 + 12 * dy**2 * t**2)) % reduced

    width = len(range(ux, span, dx))
    height = len(range(vy, span // 4, dy))
    assert height <= reduced
    quadratic = -gamma * inv * (dx**2 + 12 * dy**2 * (aa * inv)**2) % reduced
    assert valuation(quadratic) == valuation(half)
    delta = (graph(2) - 2 * graph(1) + graph(0)) % reduced
    assert delta == 2 * quadratic % reduced
    split = 1 << ((valuation(modulus) - valuation(step) + 1) // 2)
    assert delta * split**2 % reduced == 0
    if split > 1:
        assert delta * (split // 2)**2 % reduced != 0
        stats["failed predecessor splits"] += 1
    hits = {(i, graph(i)) for i in range(width) if graph(i) < height}
    affine = set()
    for base in range(min(width, split)):
        length = len(range(base, width, split))
        offset = graph(base)
        slope = (graph(base + split) - offset) % reduced
        tangent = (slope - quadratic * split**2) % reduced
        stats["wrong tangent slopes"] += tangent != slope
        stats["branches"] += 1
        for index, j in ranks(length, height, reduced, slope, offset, stats):
            affine.add((base + split * index, j))
    assert affine == hits
    if dx > 1 and dy > 1:
        stats["both nonunit"] += 1
        stats["both nonunit hits"] += len(hits)
    actual = {(ux + dx * i, low + 4 * (vy + dy * j)) for i, j in hits}
    missing_carry = set()
    linear = set()
    for u, v in product(range(span), range(span // 4)):
        value = a * u + b * v
        if (value - c) % modulus == 0:
            linear.add((u, low + 4 * v))
        value += half * (u**2 + 12 * v**2)
        if (value - rhs // 4) % modulus == 0:
            missing_carry.add((u, low + 4 * v))
    stats["wrong linear boxes"] += linear != actual
    stats["wrong carry boxes"] += missing_carry != actual
    return actual


def graphs():
    stats = Counter()
    for w, r in ((10, 2), (11, 2), (12, 3), (13, 3), (14, 4)):
        q = (w + r + 1) // 3
        for odd, first in product((3, 15, 21, 105), (31, 127)):
            m, step = odd << w, odd << q
            span = m // (4 * step)
            period = (odd // 3) << r
            modulus = exact(m * period, 8 * step)
            for x, y in coarse_examples(q, odd, first):
                for left, bottom in ((0, 0), (1, 3)):
                    origin_x = x + left * (m // 4)
                    origin_y = y + bottom * (m // 4)
                    reference = defaultdict(set)
                    for u, v in product(range(span), repeat=2):
                        value = norm(origin_x + step * u, origin_y + step * v)
                        index, remainder = divmod(value - first, m)
                        if not remainder:
                            reference[index % period].add((u, v))
                    for suffix in sorted({0, 1, *sorted(reference)[:2]}):
                        result = graph_box(origin_x, origin_y, step, first + m * suffix,
                                           span, modulus, stats)
                        assert result == reference[suffix]
                        stats["boxes"] += 1
                        stats["points"] += len(result)
    assert stats["both nonunit hits"] and stats["empty"]
    assert stats["wrong tangent slopes"] and stats["wrong carry boxes"] and stats["wrong linear boxes"]
    print("quadratic graphs", dict(stats))


def conic(modulus, target):
    ys = defaultdict(list)
    for y in range(modulus):
        ys[3 * y * y % modulus].append(y)
    return [(x, y) for x in range(modulus) for y in ys[(target - 4 * x * x) % modulus]]


def incidences(w, q, r, odd, first, stats):
    """Check local probabilities by enumeration, then combine with CRT."""
    step = odd << q
    d = w + r - q - 3
    dyadic = 1 << d
    z = odd // 3
    xs = conic(1 << w, first)
    zs = conic(z, first)
    assert len(xs) == 2 << w
    odd_counts = {(u, v): sum((u * x + 3 * v * y) % z == 0 for x, y in zs)
                  for u, v in product(range(z), repeat=2)}
    assert sum(odd_counts.values()) == z * len(zs)
    span = 1 << (w - q - 1)
    height = span // 4
    counts = {}
    for u, v in product(range(1 - span, span), range(1 - height, height)):
        if not (u or v):
            continue
        offset = step // 2 * (u**2 + 12 * v**2)
        actual = sum((u * x + 3 * v * y + offset) % dyadic == 0 for x, y in xs)
        if u % dyadic == v % dyadic == 0:
            assert actual == len(xs)
            stats["wrapped displacements"] += 1
        elif u and v and valuation(u) == valuation(v):
            assert actual * dyadic == len(xs) << (valuation(u) + 1)
        else:
            assert actual == 0
        counts[u, v] = 6 * actual * odd_counts[u % z, v % z]
        stats["local displacements"] += 1
    return counts


def collisions():
    stats = Counter()
    first = 31
    for w, odd in product((7, 8, 9), (3, 15, 21)):
        m = odd << w
        period_points = conic(m, first)
        for q, r in product((3, 4), (1, 2, 3)):
            step = odd << q
            suffixes = (odd // 3) << r
            modulus = exact(m * suffixes, 8 * step)
            span = (m // 2) // step
            sets = {(x % step, y % step) for x, y in period_points}
            boxes = len(sets) * suffixes
            assert len(period_points) * modulus == boxes * span**2
            local = incidences(w, q, r, odd, first, stats)
            split_bits = max(0, (valuation(modulus) - q + 1) // 2)
            stats["non-nilpotent panels"] += (step // 2)**2 % modulus != 0
            for left, bottom in ((0, 0), (1, 3)):
                x0, y0 = left * (m // 2), bottom * (m // 2)
                tile = [(x0 + (x - x0) % m, y0 + (y - y0) % m)
                        for x, y in period_points
                        if (x - x0) % m < m // 2 and (y - y0) % m < m // 2]
                groups = defaultdict(list)
                for x, y in tile:
                    c = exact(norm(x, y) - first, m) % suffixes
                    groups[x % step, y % step, c].append((x, y))
                histogram = Counter()
                for points in groups.values():
                    for (x, y), (xx, yy) in permutations(points, 2):
                        u, v = exact(xx - x, step), exact(yy - y, 4 * step)
                        extra = step // 2 * (u**2 + 12 * v**2)
                        assert (u * x + 3 * v * y + extra) % modulus == 0
                        histogram[u, v] += 1
                        if u % (1 << valuation(modulus)) == v % (1 << valuation(modulus)) == 0:
                            continue
                        assert valuation(u) == valuation(v)
                        if u % 2 == 0:
                            middle = norm((x + xx) // 2, (y + yy) // 2)
                            valid = (middle - norm(x, y)) % (m * suffixes) == 0
                            if valid:
                                assert valuation(u) >= split_bits + 1
                            elif valuation(u) >= split_bits + 1:
                                stats["midpoint carry failures"] += 1
                            stats["valid midpoints" if valid else "invalid midpoints"] += 1
                assert sum(histogram.values()) + len(tile) == sum(len(g)**2 for g in groups.values())
                assert all(count <= local[shift] for shift, count in histogram.items())
                tail = sum(count for (u, v), count in local.items()
                           if u and v and valuation(u) >= split_bits)
                bound = 4 * span**2 + 4 * w * span * (odd // 3) * (1 << split_bits)
                assert tail * modulus * (1 << split_bits) <= len(period_points) * bound
                assert len(groups) <= boxes
                stats["ordered pairs"] += sum(histogram.values())
                stats["empty boxes"] += boxes - len(groups)
                stats["tiles"] += 1
                if odd == 15:
                    slope = 288
                    guards = (3 * slope, slope**2)
                    forbidden = {(-exact(first + offset, 5) * pow(m // 5, -1, 5)) % 5
                                 for offset in guards}
                    assert len(forbidden) == 2
                    passed = sum(len(g) for (_, _, c), g in groups.items() if c % 5 not in forbidden)
                    assert passed == sum(all((norm(x, y) + offset) % 25 for offset in guards)
                                         for x, y in tile)
                    stats["passing points"] += passed
    assert stats["non-nilpotent panels"] and stats["invalid midpoints"]
    print("collision counts", dict(stats))


def physical():
    w, z_upper = 111_070_072, 55_025_891
    for q, r in ((41_690_024, 14_000_000), (28_030_000, 28_000_000),
                 (41_777_993, 14_263_908), (28_025_045, 28_016_856)):
        n = w - q - 640
        d = w + r - q - 3
        volume = 2 * n - 2 - d - z_upper
        split = (d - q + 1) // 2
        assert d <= w - 8192 and d - n >= 8192 and q - 1 >= 8192
        assert n - z_upper >= 30_000 and volume >= 1000
        assert (q * 3 >= w + r - 1) == (r < 20_000_000)
        assert (volume + 2 - split) < -1_000_000
        assert n < 1 << 27
        # Tail per reference point, after dropping the overlap and allowing guards.
        first = 1281 + 4 + volume + 2 - split
        second = 1281 + 2 + 27 + n - d
        print("q r n d volume split remaining-address branch-upper tail-upper",
              q, r, n, d, volume, split, w - 5 - r, volume + 3 - split, max(first, second) + 1)


if __name__ == "__main__":
    graphs()
    collisions()
    physical()

