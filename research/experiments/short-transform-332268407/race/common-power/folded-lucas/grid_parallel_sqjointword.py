"""Decode a primitive normal from either end or a middle block of a sphere walk."""

from collections import Counter
from math import gcd, isqrt
from time import process_time

from flint import arb, ctx, fmpz


ROOT = (1, 1, -2)


def flip(vector, branch):
    entries = list(vector)
    entries[branch] *= -1
    return tuple(entries)


def reflect(vector):
    correction = 2 * sum(vector)
    return tuple(3 * component - correction for component in vector)


def branch_step(vector, branch):
    return reflect(flip(vector, branch))


def third(vector):
    assert all(component % 3 == 0 for component in vector)
    return tuple(component // 3 for component in vector)


def next_branch(normal):
    index, = (i for i, value in enumerate(normal) if value % 3 == 0)
    return index


def first_row(word):
    """First row of the branch product, without constructing a matrix."""
    row = (1, 0, 0)
    for branch in reversed(word):
        row = flip(reflect(row), branch)
    return row


def first_column(word):
    column = (1, 0, 0)
    for branch in word:
        column = branch_step(column, branch)
    return column


def slope(word):
    row = first_row(word)
    modulus = 3 ** len(word)
    return (row[1] - row[0]) * pow(sum(row), -1, modulus) % modulus


def reduce_pair(residue, period, weights):
    """Gauss reduction in a diagonal metric, with positive second coordinate."""
    def inner(first, second):
        return (weights[0] * first[0] * second[0]
                + weights[1] * first[1] * second[1])

    short, long = (residue, 1), (period, 0)
    while True:
        if inner(short, short) > inner(long, long):
            short, long = long, short
        norm = inner(short, short)
        dot = inner(short, long)
        if 2 * abs(dot) <= norm:
            return short if short[1] >= 0 else (-short[0], -short[1])
        multiple = (2 * dot + norm) // (2 * norm)
        long = tuple(x - multiple * y for x, y in zip(long, short))


def decode(word):
    modulus = 3 ** len(word)
    residue = slope(word)
    if residue % 2 == 0:
        residue += modulus
    return reduce_pair(residue, 2 * modulus, (3, 2))


def decode_suffix(word):
    modulus = 3 ** len(word)
    column = first_column(word)
    residue = column[2] * pow(column[1], -1, modulus) % modulus
    return reduce_pair(residue, modulus, (1, 1))


def decode_middle(word):
    """Reduced examples only. Enumerate short vectors on the modular line."""
    radius = len(word) // 2
    assert len(word) == 2 * radius
    modulus = 3 ** radius
    a, b, c = first_column(word[:radius])
    x, y, z = first_row(word[radius:])
    line = (b * z - c * y, c * x - a * z, a * y - b * x)
    pivot = next(value for value in line if value % 3)
    inverse = pow(pivot, -1, modulus)
    direction = [value * inverse % modulus for value in line]
    best = modulus
    for coefficient in range(1, isqrt(modulus - 1) + 1):
        residues = [value * coefficient % modulus for value in direction]
        norm = sum(min(r, modulus - r) ** 2 for r in residues)
        best = min(best, norm)
    return best


def prefix_length(p):
    length = 0
    while 24 * 9 ** length <= p * p:
        length += 1
    return length


def window_radius(p):
    radius = 0
    while 9 ** radius <= p:
        radius += 1
    return radius


def prefixes(length):
    modulus = 3 ** length
    seen = set()
    for z in range(modulus):
        normal = (z + 1, z - 1, z)
        word = []
        for _ in range(length):
            branch = next_branch(normal)
            word.append(branch)
            normal = third(branch_step(normal, branch))
        assert slope(word) == z
        seen.add(bytes(word))
    assert len(seen) == modulus
    print("Distinct prefixes and exact slope round trips", len(seen))


def sphere_examples():
    """Enumerate all paths and use the terminal gcd, independently of the decoder."""
    layer = [(ROOT, b"")]
    counts = Counter()
    for depth in range(9):
        for (t, x, y), word in layer:
            counts["incidences"] += 1
            scale = gcd(x, y)
            normal = (0, y // scale, -x // scale)
            p = sum(a * a for a in normal)
            if not fmpz(p).is_prime():
                continue
            counts["prime normals"] += 1
            assert t * t + p * scale * scale == 6 * 9 ** depth
            for branch in reversed(word):
                normal = third(flip(reflect(normal), branch))
                assert next_branch(normal) == branch
            z = normal[2]
            d = normal[0] - z
            assert normal == (z + d, z - d, z)
            assert p == 3 * z * z + 2 * d * d
            assert z % 2 and d % 2 and d % 3
            if word:
                assert (slope(word) * d - z) % 3 ** depth == 0
            length = prefix_length(p)
            if length <= depth:
                if d < 0:
                    z, d = -z, -d
                assert decode(word[:length]) == (z, d)
                counts["decoded"] += 1
        if depth < 8:
            layer = [(branch_step(w, i), word + bytes([i]))
                     for w, word in layer for i in range(3)]
    print("Sphere enumeration", dict(counts))


def path(z, d, limit, first_hit=True):
    normal = (z + d, z - d, z)
    word = []
    for _ in range(limit):
        if first_hit and 0 in normal[:2]:
            break
        branch = next_branch(normal)
        word.append(branch)
        normal = third(branch_step(normal, branch))
    return bytes(word), normal


def first_hits():
    counts = Counter()
    for z in range(1, 130, 2):
        for d in range(1, 130, 2):
            p = 3 * z * z + 2 * d * d
            if d % 3 == 0 or not fmpz(p).is_prime():
                continue
            counts["primes"] += 1
            word, normal = path(z, d, 364)
            assert 0 in normal[:2]
            if normal[1] == 0:
                word = bytes(1 - i if i < 2 else 2 for i in word)
                initial = (-z, d)
            else:
                initial = (z, d)
            point = ROOT
            for i in word:
                point = branch_step(point, i)
            t, x, y = point
            scale = gcd(x, y)
            assert t * t + p * scale * scale == 6 * 9 ** len(word)
            length = prefix_length(p)
            if length <= len(word):
                assert decode(word[:length]) == initial
                counts["decoded"] += 1
            suffix = 1
            while 3 ** suffix <= p:
                suffix += 1
            if len(word) >= suffix:
                b, a = decode_suffix(word[-suffix:])
                assert b * b + a * a == p and x * b == y * a
                counts["suffix decoded"] += 1
            if len(word) >= 2 * suffix:
                center = len(word) // 2
                assert decode_middle(word[center - suffix:center + suffix]) == p
                counts["middle decoded"] += 1
            width = 2 * window_radius(p)
            windows = [word[j:j + width] for j in range(len(word) - width + 1)]
            assert len(set(windows)) == len(windows)
            counts["walks with windows"] += bool(windows)
            counts["distinct within walks"] += len(windows)
            if p == 2957:
                assert (scale, initial) == (71717, (-13, 35))
                assert point == (205849, 2079793, -3298982)
                assert (0, y // scale, -x // scale) == (0, -46, -29)
                assert length == 6 and slope(word[:length]) == 562
                print("p=2957, word, prefix length, slope, window width",
                      "".join(map(str, word)), length, slope(word[:length]), width)
    print("First zero in either odd-coordinate slot", dict(counts))
    inherited, normal = path(-1, 1, 40, first_hit=False)
    assert normal[0] == 0 and inherited == bytes([0, 1]) * 20
    print("Inherited p=5 at e=81, length-two windows, distinct",
          39, len({inherited[j:j + 2] for j in range(39)}))


def target_bounds():
    cap = arb(10) ** 200_000_000
    length = 419_180_654
    suffix = 419_180_655
    radius = 209_590_328
    assert 24 * arb(9) ** (length - 1) < cap * cap < 24 * arb(9) ** length
    assert arb(3) ** (suffix - 1) < cap < arb(3) ** suffix
    assert arb(9) ** (radius - 1) < cap < arb(9) ** radius
    depth = (arb(3) ** 201_326_595 - 1) / 2
    rules = (depth - 2 * radius + 1) / (2 * radius - 1)
    log_rules = rules.log() / arb(10).log()
    assert log_rules > arb(96_057_188) + arb(69) / 100
    print("Target prefix length, window width, log10(grammar lower bound)",
          length, 2 * radius, float(log_rules))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    target_bounds()
    prefixes(8)
    sphere_examples()
    first_hits()
    print("CPU seconds", process_time() - start)
