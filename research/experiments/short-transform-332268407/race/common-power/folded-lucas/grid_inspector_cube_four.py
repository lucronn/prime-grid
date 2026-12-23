"""Recover the total prime multiplicity from four small divisor-count residues."""

import resource
from itertools import combinations_with_replacement
from math import comb, gcd, isqrt, lcm, prod
from statistics import median
from time import process_time

from flint import ctx, fmpz

from grid_inspector_prune import prime_list

LIMIT = 24 * 30**4
SLOPE_WEIGHTS = (48, -36, 16, -3)
MODULI = tuple(12 * LIMIT // gcd(w, 12 * LIMIT) for w in SLOPE_WEIGHTS)
GATES = (60, 45, 5, 25)


def multiplicity(counts):
    """If the local tests pass, return Omega modulo LIMIT."""
    if any(
        (c - k - 1) % m for k, (c, m) in enumerate(zip(counts, GATES, strict=True), 1)
    ):
        return None
    slope = sum(w * c for w, c in zip(SLOPE_WEIGHTS, counts, strict=True)) - 25
    assert slope % 12 == 0
    return slope // 12 % LIMIT


def profile(exponents):
    return tuple(
        prod(1 + k * e for e in exponents) % m for k, m in enumerate(MODULI, 1)
    )


def ordinary_points(n, real):
    """One representative per ideal, using a half-open unit interval."""
    out = set()
    radius = isqrt(n // 2) if real else isqrt(n)
    step = 1 if real else 2
    for y in range(0, radius + 1, step):
        x2 = n + 2 * y * y if real else n - y * y
        x = isqrt(x2)
        if x * x != x2:
            continue
        if not real and x % 4 != 1:
            x = -x
        out.add((x, y))
        out.add((x, -y))
    return out


def products(left, right, target, real):
    """Reduce products to the unit interval for the target norm."""
    out = set()
    for a, b in left:
        for c, d in right:
            y = a * d + b * c
            if real:
                x = a * c + 2 * b * d
                if 2 * y * y > target:
                    sign = 1 if y > 0 else -1
                    x, y = 3 * x - 4 * sign * y, 3 * y - 2 * sign * x
            else:
                x = a * c - b * d
            out.add((x, y))
    return out


def power_counts(n, real, check=False):
    base = ordinary_points(n, real)
    points = base
    counts = []
    for k, m in enumerate(MODULI, 1):
        if k > 1:
            points = products(points, base, n**k, real)
        if check:
            assert points == ordinary_points(n**k, real)
        counts.append(len(points) % m)
    return tuple(counts)


def audit_profiles():
    assert MODULI == (4_860_000, 6_480_000, 14_580_000, 77_760_000)
    assert all(m % g == 0 for m, g in zip(MODULI, GATES, strict=True))
    assert sum(m.bit_length() for m in MODULI) == 97
    assert lcm(*(m // gcd(m, k) for k, m in enumerate(MODULI, 1))) == LIMIT
    assert 332_436_920 < 21 * LIMIT and 500_000_117 < 29 * LIMIT
    for j in range(1, 6):
        s = sum(w * k**j for k, w in enumerate(SLOPE_WEIGHTS, 1))
        assert s == [12, 0, 0, 0, -288][j - 1]
    checked = through = 0
    for length in range(1, 8):
        for entries in combinations_with_replacement(range(1, 11), length):
            count = multiplicity(profile(entries))
            assert count is None or count == sum(entries)
            assert (count == 1) == (entries == (1,))
            checked += 1
            through += count is not None
    # These profiles force many high-degree terms to contribute.
    difficult = 0
    for e in (30, 60, 90, 210, 900, 2310):
        for times in (1, 2, 3, 4, 5, 6, 37, 99, 501, 1301, 6607):
            assert 1 + times * e < LIMIT
            counts = tuple(
                (1 + k) * pow(1 + k * e, times, m) % m for k, m in enumerate(MODULI, 1)
            )
            assert multiplicity(counts) == 1 + times * e
            difficult += 1
    # At these precisions the fourth count can matter.
    witness = tuple(
        (1 + k) * pow(1 + 30 * k, 324_000, m) % m for k, m in enumerate(MODULI, 1)
    )
    assert (
        witness[:3] == (2, 3, 4)
        and witness[3] != 5
        and multiplicity(witness) == 9_720_001
    )
    assert profile((LIMIT + 1,)) == (2, 3, 4, 5)
    assert checked == comb(17, 7) - 1
    print(
        "Profiles, gate passes, long profiles, fourth-count control",
        checked,
        through,
        difficult,
        witness,
    )


def audit_small():
    # Count divisors of the four powers by a separate integer loop.
    checks = 0
    for real, labels in (
        (False, [1 + 16 * k * k for k in range(1, 11)]),
        (True, [7, 17, 23, 31, 49, 71, 119, 127]),
    ):
        for n in labels:
            got = power_counts(n, real, check=True)
            want = []
            for k in range(1, 5):
                target = n**k
                root = isqrt(target)
                want.append(
                    2 * sum(target % i == 0 for i in range(1, root + 1))
                    - (target == root**2)
                )
            assert got == tuple(want)
            checks += 4
    print("Full norm-set and direct divisor checks", checks)


def bench(name, labels, real):
    times = [[], [], []]
    for _ in range(3):
        start = process_time()
        results = [multiplicity(power_counts(n, real)) == 1 for n in labels]
        times[0].append(process_time() - start)
        start = process_time()
        plain = [len(ordinary_points(n, real)) == 2 for n in labels]
        times[1].append(process_time() - start)
        start = process_time()
        for _ in range(100):
            expected = [bool(fmpz(n).is_prime()) for n in labels]
        times[2].append((process_time() - start) / 100)
        assert results == plain == expected
    print(
        name,
        len(labels),
        sum(results),
        max(labels).bit_length(),
        [round(1000 * median(t), 6) for t in times],
    )


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (8, 9))
    ctx.threads = 1
    audit_profiles()
    audit_small()
    bench("Quartics", [1 + (8 * t) ** 4 for t in range(1, 33)], False)
    bench("Squares", [1 + 16 * t * t for t in range(1, 513)], False)
    bench("Mersenne", [2**p - 1 for p in prime_list(37) if p > 2], True)
