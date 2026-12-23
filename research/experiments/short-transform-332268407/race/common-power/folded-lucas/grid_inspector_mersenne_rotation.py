"""Positive binary counts for Mersenne prime exponents congruent to three modulo four."""

import resource
from collections import defaultdict
from math import isqrt
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz


def reduced(p):
    """One reduced form for each inverse pair, grouped by leading coefficient."""
    assert p > 3 and p % 4 == 3 and fmpz(p).is_prime()
    a = np.arange(isqrt(p // 3) + 1, dtype=np.int64)
    groups = defaultdict(list)
    for b in range(1, len(a), 2):
        n = (p + b * b) // 4
        span = a[b : isqrt(n) + 1]
        for lead in span[n % span == 0]:
            groups[int(lead)].append(b)
    assert groups[1] == [1]
    return groups


def roots(p, a):
    r = pow(4 * a, (p + 1) // 4, p)
    assert r * r % p == 4 * a % p
    return r, p - r


def grouped(p, n, forms):
    """Count X,Y positive with the reduction condition and X in two residue classes."""
    assert n % p == 1
    total = scanned = 0
    points = []
    for a, middle in forms.items():
        end = 4 * a * n
        for start in roots(p, a):
            for x in range(start, isqrt(end) + 1, p):
                scanned += 1
                y2 = (end - x * x) // p
                y = isqrt(y2)
                if not y or y * y != y2:
                    continue
                matches = [
                    b
                    for b in middle
                    if (x - b * y) % (2 * a) == 0 or (x + b * y) % (2 * a) == 0
                ]
                assert len(matches) <= 1
                if matches:
                    points.append((a, matches[0], x, y))
                    total += 1
    return total, scanned, points


def ungrouped(p, n, forms):
    """Separate signed forms, y by y, with no restriction on X modulo p."""
    count = 0
    for a, middle in forms.items():
        for b in middle:
            for v in (b,) if a == 1 else (b, -b):
                c = (p + v * v) // (4 * a)
                for y in range(1, isqrt(4 * a * n // p) + 1):
                    x2 = 4 * a * n - p * y * y
                    x = isqrt(x2)
                    if x * x != x2:
                        continue
                    assert x > 0
                    for sign in (1, -1):
                        u, rem = divmod(sign * x - v * y, 2 * a)
                        if not rem:
                            assert a * u * u + v * u * y + c * y * y == n
                            count += 1
    return count


def ternary(n):
    """Literal count from the three unary series, including its signs convention."""
    total = 0
    for x in range(3, isqrt(2 * n) + 1, 6):
        limit = 2 * n - x * x
        for y in range(1, isqrt(limit) + 1, 2):
            if y % 3:
                z = isqrt(limit - y * y) // 2
                if z % 2 and z % 3 and 4 * z * z == limit - y * y:
                    total += 1
    return total


def controls():
    count = 0
    for p in (7, 11, 19, 23, 31, 43, 47, 59, 71, 103, 191, 239, 311, 431, 719):
        forms = reduced(p)
        candidates = [
            2 * k * p + 1 for k in range(1, 128) if fmpz(2 * k * p + 1).is_prime()
        ]
        u, v, w = candidates[:3]
        for n, expected in (
            (u, 1),
            (v, 1),
            (w, 1),
            (u * v, 2),
            (u**3, 2),
            (u * u * v, 3),
        ):
            got, _, _ = grouped(p, n, forms)
            assert got == expected
            if n < 10**8:
                assert ungrouped(p, n, forms) == 2 * expected
            count += 1
    print("Split controls", count)
    for p in (7, 11, 19, 23, 31, 43, 47):
        forms = reduced(p)
        n = (1 << p) - 1
        got, scanned, points = grouped(p, n, forms)
        assert got == sum(n % d == 0 for d in range(1, isqrt(n) + 1, 2))
        assert (got == 1) == bool(fmpz(n).is_prime())
        if p <= 31:
            assert ungrouped(p, n, forms) == 2 * got
        if p <= 23:
            original = ternary(n)
            assert original % 2 == got % 2
            print("Ternary p, total", p, original)
        print("Mersenne p, pairs, scans, points", p, got, scanned, points)


def full_size():
    for p in (332_192_831, 332_237_683, 334_424_399):
        forms = reduced(p)
        reps = sum(map(len, forms.values()))
        class_number = 2 * reps - 1
        assert all(
            a <= (p + b * b) // (4 * a) and (p + b * b) % (4 * a) == 0
            for a, middle in forms.items()
            for b in middle
        )
        assert len({x for a in forms for x in roots(p, a)}) == 2 * len(forms)
        width = sum(4 * arb(a).sqrt() / p for a in forms)
        print(
            "Exponent, class number, inverse pairs, leading coefficients, largest, width",
            p,
            class_number,
            reps,
            len(forms),
            max(forms),
            width.str(12),
        )
        if p == 332_237_683:
            assert (class_number, reps, len(forms), max(forms)) == (
                2515,
                1258,
                936,
                10483,
            )
            assert width < arb("0.000721")


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (5, 6))
    ctx.prec = 128
    ctx.threads = 1
    start = process_time()
    controls()
    full_size()
    print("Single-thread CPU seconds", process_time() - start)
