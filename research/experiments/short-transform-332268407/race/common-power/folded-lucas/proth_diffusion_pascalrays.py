"""Exact Pascal contributions of rational directions in the shared circle sweep."""

from collections import Counter
from math import gcd, isqrt
from time import process_time

from proth_diffusion_pascalstrips import high_labels, probes, seed_bits
from proth_eta import COUNT, EXPONENT
from proth_eta_strips import simple_root


def directions(limit):
    for p in range(1, isqrt(limit // 4) + 1):
        for q in range(1, isqrt(limit - 4 * p * p) + 1, 2):
            if gcd(p, q) == 1:
                yield p, q


def offsets(m, size, p, q):
    """Signed u for the entire residue class, including both signs of Y."""
    g = q * q + 4 * p * p
    a = q * q - 4 * p * p
    b = 4 * p * q
    bound = isqrt((3 * size - 1) // 2)
    unit = pow(2, (m + 1) // 2, g)
    root = a * pow(b * unit, -1, g) % g
    assert (b + a * root * unit) % g == 0
    for u in range(-bound + (root + bound) % g, bound + 1, g):
        if u % 3:
            yield u


def direct(m, size, p, q):
    """Enumerate the possible even coordinates and solve the odd coordinate anew."""
    base = 1 << seed_bits(m, size)
    cap = isqrt(1 + ((3 * size - 1) << m))
    s = p * pow(q, -1, base) % base
    residue = s * pow(1 + 4 * s * s, -1, base) % base
    bound = cap // 4
    for b in range(-bound + (bound + residue) % base, bound + 1, base):
        a = simple_root(4, 1, b * b, b % 2, m - 4)
        modulus = 1 << (m - 4)
        if 2 * a > modulus:
            a -= modulus
        x, y = 1 + 8 * a, 4 * b
        h, rem = divmod(x * x + y * y - 1, 1 << m)
        assert not rem
        if h < 3 * size and h % 3 == 2:
            yield x, y


def controls():
    rows = pairs = 0
    for m in (37, 41, 47):
        size = 64
        base = 1 << seed_bits(m, size)
        cap = isqrt(1 + ((3 * size - 1) << m))
        limit = (8 * base * base - 1) // (cap + 1)
        seeds = set()
        for p, q in directions(limit):
            s = p * pow(q, -1, base) % base
            assert s not in seeds and -s % base not in seeds
            seeds.add(s)
            g, a, b = q * q + 4 * p * p, q * q - 4 * p * p, 4 * p * q
            expected = set()
            for u in offsets(m, size, p, q):
                v = u << ((m + 1) // 2)
                x, y = (a - b * v) // g, (b + a * v) // g
                assert x * x + y * y == 1 + v * v
                assert x % 8 == 1 and (y & -y) == 4 * (p & -p)
                expected.add((x, y))
            assert expected == set(direct(m, size, p, q))
            rows += 1
            pairs += len(expected)
    print("Directly checked rows and signed pairs", rows, pairs)


def target():
    k = seed_bits(EXPONENT, COUNT)
    radius_bits = (EXPONENT + (3 * COUNT - 1).bit_length() + 1) // 2
    height_bits = 2 * k + 3 - radius_bits
    assert (radius_bits, height_bits) == (166_096_418, 55_365_473)
    side_bits = (height_bits - 3) // 2
    assert 2 * side_bits + 1 < k
    print("Lower seed exponent, total seed exponent", 2 * side_bits - 2, k - 1)
    labels = Counter()
    levels = Counter()
    rows = occupied = 0
    for p, q in directions(1 << 17):
        rows += 1
        used = False
        for u in offsets(EXPONENT, COUNT, p, q):
            labels[2 * (u * u - 1) // 3] += 1
            levels[1 + (p & -p).bit_length()] += 1
            used = True
        occupied += used
    odd = {t for t, n in labels.items() if n % 2}
    answers = probes(COUNT, odd)
    for t, bit in answers.items():
        x = (t + (COUNT + 2) // 3) % COUNT
        assert (
            sum(n for s, n in labels.items() if s <= t and (t - s) & ~x == 0) % 2 == bit
        )
    print(
        "Rays, occupied, points, labels, odd labels, odd probes",
        rows,
        occupied,
        labels.total(),
        len(labels),
        len(odd),
        sum(answers.values()),
    )
    print("Valuations", sorted(levels.items()))
    assert (
        rows,
        occupied,
        labels.total(),
        len(labels),
        len(odd),
        sum(answers.values()),
    ) == (20868, 6942, 23118, 5813, 4198, 110)
    assert min(levels) == 2 and max(levels) == 9
    high = high_labels()
    combined = probes(COUNT, high ^ odd)
    prior = probes(COUNT, high)
    assert (len(high ^ odd), len(combined), sum(combined.values())) == (2503, 191, 100)
    assert all(combined[t] == (prior[t] ^ answers[t]) for t in combined)
    print(
        "Combined partial labels and odd probes",
        len(high ^ odd),
        sum(combined.values()),
    )
    openings = [(prior[t], answers[t], combined[t]) for t in (36350633, 61516457)]
    assert openings == [(0, 1, 1), (1, 1, 0)]
    print("Opening parts (high, rational, combined)", openings)


if __name__ == "__main__":
    start = process_time()
    controls()
    target()
    print("CPU seconds", round(process_time() - start, 4))
