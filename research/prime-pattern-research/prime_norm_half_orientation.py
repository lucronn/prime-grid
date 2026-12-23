"""Exact toy tests for the one-side trit protocol. No full-size labels."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import gcd, isqrt, prod


TOY_MODULUS = 64 * 3 * 5 * 7
RESIDUES = (1, 3, 2)  # 1, c, c^2 modulo seven
TARGET = next(
    n for n in range(31, TOY_MODULUS, 64)
    if (n % 3, n % 5, n % 7) == (1, 2, 3)
)


def primes_through(limit):
    flags = bytearray([1]) * (limit + 1)
    for p in range(2, isqrt(limit) + 1):
        if flags[p]:
            flags[p * p::p] = bytes((limit - p * p) // p + 1)
    return [p for p in range(2, limit + 1) if flags[p]]


def witnesses():
    short = defaultdict(list)
    last = defaultdict(list)
    for p in primes_through(200_000):
        if gcd(p, TOY_MODULUS) == 1:
            last[p % TOY_MODULUS].append(p)
            if p <= 2048:
                short[p % 7].append(p)

    def build(kind, classes):
        for prefix in product(*(short[u] for u in classes)):
            if len(prefix) == 2 and prefix[0] >= prefix[1]:
                continue
            small = prod(prefix)
            for p in last[TARGET * pow(small, -1, TOY_MODULUS) % TOY_MODULUS]:
                if prefix and p <= prefix[-1]:
                    continue
                if len(prefix) == 2 and (small > p) != (kind == "balanced"):
                    continue
                return prefix + (p,)
        raise AssertionError((kind, classes))

    yield "prime", build("prime", ())
    for u in RESIDUES:
        yield f"semi-{u}", build("semi", (u,))
    yield "balanced", build("balanced", (1, 1))
    for u in RESIDUES:
        yield f"unbalanced-1-{u}", build("unbalanced", (1, u))
    yield "unbalanced-3-3", build("unbalanced", (3, 3))


def divisor_profile(name, primes):
    n = prod(primes)
    assert n % TOY_MODULUS == TARGET
    assert list(primes) == sorted(set(primes))
    signs = {
        prod(subset): (-1) ** size
        for size in range(len(primes) + 1)
        for subset in combinations(primes, size)
    }
    assert len(signs) == 2 ** len(primes)
    ordered = sorted(signs)
    pairs = []
    for d, upper in zip(ordered[:len(ordered) // 2], reversed(ordered)):
        assert d * upper == n and d * d < n
        assert signs[d] * signs[upper] == signs[n]
        assert (d % 7) * (upper % 7) % 7 == 3
        if d != 1:
            pairs.append((RESIDUES.index(d % 7), signs[d], signs[upper]))
    if name == "balanced":
        assert all(left == -1 for _, left, _ in pairs)
    if name.startswith("unbalanced"):
        assert [left for _, left, _ in pairs] == [-1, -1, 1]
    print(name, primes, n)
    return signs[n], int(len(primes) == 1), pairs


def check_tables():
    rows = [divisor_profile(name, primes) for name, primes in witnesses()]
    histogram = Counter()
    omitted = Counter()
    solutions = [0] * 512
    for orientation in product((0, 1), repeat=3):
        # On odd labels index 2u means f(u) and index 2u+1 means g(u).
        lookups = []
        for sign, truth, pairs in rows:
            indices = []
            for u, lower, upper in pairs:
                selected = upper if orientation[u] else lower
                odd_lower = -selected if orientation[u] else selected
                indices.append(2 * u + int(odd_lower == 1))
            lookups.append((6 + int(sign == 1), truth, indices))
        for table in product(range(3), repeat=8):
            misses = []
            for index, (offset, truth, indices) in enumerate(lookups):
                trit = table[offset] + sum(table[i] for i in indices)
                if trit % 3 != truth:
                    misses.append(index)
            histogram[len(misses)] += 1
            solutions[511 - sum(1 << i for i in misses)] += 1
            if len(misses) == 1:
                omitted[misses[0]] += 1
    assert sum(histogram.values()) == 52_488 and histogram[0] == 0
    print("miss histogram", sorted(histogram.items()))
    print("solutions with one profile dropped", [omitted[i] for i in range(9)])
    # Exploratory minimization. Count tables satisfying at least a given subset.
    for bit in range(9):
        for mask in range(512):
            if not mask & (1 << bit):
                solutions[mask] += solutions[mask | (1 << bit)]
    failures = [
        tuple(i for i in range(9) if mask & (1 << i))
        for mask, count in enumerate(solutions) if count == 0
    ]
    assert len(failures) == 7 and min(map(len, failures)) == 7
    print("minimal obstructions", [f for f in failures if len(f) == 7])


def check_characters():
    # Exact sixth roots in F_13. Units modulo 21 split as C6 x C2.
    root = 4
    assert pow(root, 3, 13) == 12 and pow(root, 2, 13) != 1
    exponents = {pow(3, j, 7): j for j in range(6)}
    units = [u for u in range(21) if gcd(u, 21) == 1]

    def value(u, a, b):
        exponent = a * exponents[u % 7] + 3 * b * (u % 3 - 1)
        return pow(root, exponent, 13)

    for u, v in product(units, repeat=2):
        quotient = u * pow(v, -1, 21) % 21
        totals = [sum(value(quotient, a, b) for a in range(6)) % 13 for b in range(2)]
        assert sum(totals) % 13 == 12 * (u == v)
        assert totals[0] == 6 * (u % 7 == v % 7)
    for a, twist in product(range(6), repeat=2):
        assert sum(value(u, a + twist, 1) for u in units) % 13 == 0

    checks = 0
    for r in (1, 2, 3):
        for classes in product(range(1, 7), repeat=r):
            lists = [[u for u in units if u % 7 == residue] for residue in classes]
            for target in units:
                if target % 7 != prod(classes) % 7:
                    continue
                direct = sum(
                    prod(row) for row in product(*lists) if prod(row) % 21 == target
                )
                terms = []
                for b in range(2):
                    subtotal = 0
                    for a in range(6):
                        subtotal += value(pow(target, -1, 21), a, b) * prod(
                            sum(u * value(u, a, b) for u in axis) for axis in lists
                        )
                    terms.append(subtotal)
                assert (terms[0] - 6 * prod(map(sum, lists))) % 13 == 0
                assert (sum(terms) - 12 * direct) % 13 == 0
                checks += 1
    print("character checks", len(units)**2, 36, checks)


def check_margins():
    k = 166_096_420
    bits = 2 * k
    log_two_upper = Fraction(7, 10)
    assert (bits - 27) // 8 - 1 >= 41_524_100
    assert 5 * 41_524_100 > k + 458
    assert (k + 1) * log_two_upper + 1 < 2**27
    assert bits * log_two_upper < 2**28
    assert (bits + 1) * log_two_upper < 2**28
    # Integrals of 2 min(h,4/(h t^2)), h=1/8, split at t=16.
    assert Fraction(4 + 4, 3) < 4
    assert Fraction(4 * 4 + 4 * (4 + 1), 3) < 32
    constant = 36 * 2**56 * (4 * 2**27 + 32) + 6 * 2**28
    assert constant < 2**92 and 36 * 2**56 * 4 < 2**(92 - 26)
    scale = Fraction(1, 2**26)
    head = 1 + 64 * scale
    assert head**3 < 2
    tail = head**3 + 3 * head**2 * scale + 6 * head * scale**2 + 6 * scale**3
    assert Fraction(2, 3) * tail < 2
    assert 60 + 62 + 32 < 40_000_000 // 2
    assert 3 * 92 + 2 == 278
    assert -27 - 82 + 456 - 64 == 283
    assert 2**283 - 2**278 > (2**198 + 1) * 2**84
    assert 400 + bits - 3 * 117_521_799 + 1 < 0
    h = 8192
    for n, capacity in ((2_676_000, 2**21), (1_338_000, 2**20)):
        assert n * 1024 < 2**32
        ratio = Fraction(782087 * n, 1_000_000 * capacity)
        tail_log = (ratio - 1) * h + Fraction((n - capacity) * h * (h - 1),
                                               2 * n * (capacity - h))
        assert tail_log < -14 * Fraction(694, 1000)
        print("overflow main log bound", n, float(tail_log))
    assert 18 * (Fraction(1, 2**14) + Fraction(1, 2**99)) < Fraction(11, 10_000)
    print("analytic margins passed", constant.bit_length())


if __name__ == "__main__":
    check_tables()
    check_characters()
    check_margins()
