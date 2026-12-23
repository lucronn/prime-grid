"""A single ternary rotation search for the ordinary prime-grid marks."""

from collections import Counter, defaultdict
from math import isqrt
from time import process_time

from flint import arb, ctx, fmpz

from grid_sphere_hurwitzproof import witness
from grid_sphere_plain import S, candidate
from grid_sphere_plaincheck import locate, read_class

SMALL = (
    (1, 3, 6, 39),
    (1, 4, 6, 75),
    (2, 3, 7, 237),
    (2, 4, 7, 165),
    (4, 3, 8, 705),
    (4, 4, 8, 723),
    (8, 3, 10, 2811),
    (8, 4, 10, 2883),
)


def seeds(top):
    """One point per absolute triple. The order of coordinates is t,y,x."""
    for t in range(1, isqrt(4 * top) + 1, 2):
        if t % 3 == 0:
            continue
        rest = 4 * top - t * t
        for y in range(1, isqrt(rest // 2) + 1, 2):
            square = rest - 2 * y * y
            x = isqrt(square)
            if x * x == square:
                assert x % 6 == 3 and y % 3
                yield (t if t % 3 == 1 else -t, y if y % 3 == 2 else -y, x)


def children(t, y, x):
    return (
        (-t + 4 * y, -2 * t - y, 3 * x),
        (x - 4 * y, 2 * x + y, 3 * t),
        (-x - 4 * y, -2 * x + y, -3 * t),
    )


def pullbacks(a, b, c):
    return (
        (-a - 2 * b, 4 * a - b, 3 * c),
        (3 * c, -4 * a + b, a + 2 * b),
        (-3 * c, -4 * a + b, -a - 2 * b),
    )


def suffix_rows(length):
    rows = [(1, 0, 0)]
    for _ in range(length):
        rows = [child for row in rows for child in pullbacks(*row)]
    return rows


def middle_columns(length):
    if length == 0:
        yield ((1, 0, 0), (0, 1, 0), (0, 0, 1))
        return
    for first, second, third in middle_columns(length - 1):
        yield from zip(children(*first), children(*second), children(*third))


def joined(s, top, center, stride):
    """Return multiplicities, retaining only the t coordinate of each endpoint."""
    if s < 2 or top <= 0 or top % 18 != 3 or stride < 1:
        raise ValueError("Need s >= 2, positive T = 3 mod 18 and positive stride")
    start = list(seeds(top))
    length = s // 2
    rows = suffix_rows(s - length)
    modulus = 3 ** (length + 1)
    step = 2 * 3**s
    origin = 1 + step * center
    counts = Counter()
    matched = 0
    for first, second, third in middle_columns(length):
        # The image of (1,-1,0) is common to all seeds and suffixes.
        t0, y0, x0 = (u - v for u, v in zip(first, second))
        left = defaultdict(list)
        for t, y, x in start:
            vector = tuple(
                u * t + v * y + w * x for u, v, w in zip(first, second, third)
            )
            left[vector[0] % modulus].append(vector)
        for a, b, c in rows:
            value = a * t0 + b * y0 + c * x0
            key = t0 * pow(value, -1, modulus) % modulus
            for t, y, x in left.get(key, ()):
                final = a * t + b * y + c * x
                matched += 1
                index, remainder = divmod(final - origin, step * stride)
                if remainder == 0:
                    counts[index] += 1
    visits = 3**length * (len(start) + len(rows))
    return counts, len(start), visits, matched


def direct_counts(q, top, center, stride, radius):
    result = Counter()
    for i in range(-radius, radius):
        n = 4 * top * q**2 - (1 + 2 * q * (center + stride * i)) ** 2
        for y in range(1, isqrt(n // 2) + 1, 2):
            square = n - 2 * y * y
            if isqrt(square) ** 2 == square:
                result[i] += 1
    return result


def check_tree(s, top, center, stride):
    """Directly visit the tree and check the full signed direction distribution."""
    modulus = 3 ** (s // 2 + 1)
    q = 3**s
    coarse = 0
    counts = Counter()
    leaves = 0
    for seed in seeds(top):
        layer = [seed]
        for _ in range(s):
            layer = [child for parent in layer for child in children(*parent)]
        slopes = set()
        for t, y, x in layer:
            assert t % 3 == 1 and y % 3 == 2 and x % 3 == 0
            assert t * t + 2 * y * y + x * x == 4 * top * q * q
            slopes.add(x * pow(y, -1, 3 * q) % (3 * q))
            coarse += t % modulus == 1
            index, rem = divmod(t - 1 - 2 * q * center, 2 * q * stride)
            if not rem:
                counts[index] += 1
        assert len(slopes) == q
        leaves += len(layer)
    return counts, coarse, leaves


def reduced():
    stride = 7
    checks = trees = labels = marked = successes = 0
    for radius, center, s, top in SMALL:
        q = 3**s
        begin = process_time()
        counts, size, visits, coarse = joined(s, top, center, stride)
        join_time = process_time() - begin
        if s <= 8:
            assert direct_counts(q, top, center, stride, radius) == counts
            tree_counts, pairs, leaves = check_tree(s, top, center, stride)
            assert tree_counts == counts and pairs == coarse
            trees += leaves
        begin = process_time()
        theta = read_class(q, top, center, stride, 0, 2)
        first_time = process_time() - begin
        for depth in range((2 * radius).bit_length()):
            m = 1 << depth
            for a in range(m):
                bit = (
                    theta
                    if (a, m) == (0, 2)
                    else read_class(q, top, center, stride, a, m)
                )
                assert bit == sum(v for i, v in counts.items() if i % m == a) % 2
                checks += 1

        def read(a, m, table=counts):
            return sum(v for i, v in table.items() if i % m == a) % 2

        chosen = locate(radius, read)
        begin = process_time()
        primes = []
        for i in range(-radius, radius):
            if fmpz(candidate(q, top, center + stride * i)).is_prime():
                primes.append(i)
        direct_time = process_time() - begin
        for i in primes:
            assert counts[i] % 2
        assert witness(candidate(q, top, center + stride * chosen), 7, s) == (
            chosen in primes
        )
        successes += chosen in primes
        labels += 2 * radius
        marked += sum(v % 2 for v in counts.values())
        print(
            "s,T,seeds,leaves,keys,pairs,marks,primes,chosen",
            s,
            top,
            size,
            size * q,
            visits,
            coarse,
            sorted(counts.items()),
            primes,
            chosen,
        )
        print("CPU all joined, first theta, direct", join_time, first_time, direct_time)
    print(
        "Labels, marks, classes, leaves, successes",
        labels,
        marked,
        checks,
        trees,
        successes,
    )


def full_bounds():
    ctx.prec = 128
    bits = S * arb(3).log() / arb(2).log()
    assert 110730964 < bits < 110730965
    assert bits / 2 + 1 > 55365483
    assert 1 + S * arb(3).log() < 2**27
    assert bits + 3 + 27 * (243 + 64) < 110739257
    print("Log2 of compulsory suffix probes for the balanced split", bits)


if __name__ == "__main__":
    full_bounds()
    reduced()
