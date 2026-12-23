"""An explicit 21-call odd-parity tree without a capacity solver."""

from fractions import Fraction
from functools import cache
from itertools import combinations, product
from math import isqrt

from gfn_theta_compact_mass import TMAX, U, factorial_bound
from gfn_theta_rectangle_arms_audit import M, SIDE, upper_exp


def interleave(x, y, wide, first, second):
    """Four disjoint rectangles in trial order as left, top, width, height."""
    narrow = x - wide
    return ((0, 0, wide, first), (wide, 0, narrow, second),
            (0, first, wide, y - first), (wide, second, narrow, y - second))


def three(x, y, width, height):
    return ((0, 0, width, height), (0, height, width, y - height),
            (width, 0, x - width, y))


def halve_x(x, y):
    return ((0, 0, x // 2, y), (x // 2, 0, x - x // 2, y))


def halve_y(x, y):
    return ((0, 0, x, y // 2), (0, y // 2, x, y - y // 2))


def children(x, y, depth):
    if x == y == 1383:
        return interleave(x, y, 871, 1097, 871)
    if (x, y) == (1383, 2766):
        return halve_y(x, y)
    if x == 871 and y > 9:
        return halve_y(x, y)
    if (x - 1).bit_length() + (y - 1).bit_length() <= depth:
        return halve_x(x, y) if x > 1 else halve_y(x, y)
    if y == 9:
        if x > 55:
            return halve_x(x, y)
        if x in (54, 55):
            return three(x, y, 42, 6)
        if x in (12, 13):
            return three(x, y, 10, 6)
        assert x == 3
        return halve_y(x, y)
    if x in (42, 10):
        assert y in (6, 3)
        return halve_y(x, y) if y == 6 else halve_x(x, y)
    if (x, y) == (3, 5):
        return ((0, 0, 2, 4), (2, 0, 1, 4), (0, 4, 3, 1))
    assert y == 3 and x in (21, 5)
    return three(x, y, 16 if x == 21 else 4, 2)


def check(x, y, depth, parts):
    for left, top, w, h in parts:
        assert w > 0 and h > 0 and 0 <= left <= x - w and 0 <= top <= y - h
    for (i, j, w, h), (k, m, a, b) in combinations(parts, 2):
        assert i + w <= k or k + a <= i or j + h <= m or m + b <= j
    leaves = calls = visits = paid = 0
    for trial, (_, _, w, h) in enumerate(parts, 1):
        if trial < len(parts):
            paid += w * h
        used = min(trial, len(parts) - 1)
        count, extra, cost = audit(w, h, depth - used)
        leaves += count
        calls = max(calls, used + extra)
        visits = max(visits, paid + cost)
    assert leaves == x * y and calls <= depth
    return leaves, calls, visits


@cache
def audit(x, y, depth):
    assert depth >= 0
    if x * y == 1:
        return 1, 0, 0
    return check(x, y, depth, children(x, y, depth))


def small(x, y, depth, root):
    """Literal parity oracle on every odd support, including inferred children."""
    cases = inferred = 0
    maximum = (0, 0)
    for support in range(1, 1 << (x * y)):
        if support.bit_count() % 2 == 0:
            continue
        cases += 1
        a, b, left, top = x, y, 0, 0
        calls = visits = 0
        while a * b > 1:
            parts = root if calls == 0 else children(a, b, depth - calls)
            for trial, (i, j, w, h) in enumerate(parts, 1):
                if trial == len(parts):
                    inferred += 1
                    break
                mask = sum(((1 << w) - 1) << (x * (top + j + r) + left + i)
                           for r in range(h))
                calls += 1
                visits += w * h
                if (mask & support).bit_count() % 2:
                    break
            a, b, left, top = w, h, left + i, top + j
        assert (support >> (top * x + left)) & 1
        maximum = max(maximum[0], calls), max(maximum[1], visits)
    assert maximum == (depth, x * y - 1)
    print("Tiny width, height, cases, inferred, maxima", x, y, cases, inferred, maximum)
    rates = pair_rates(x, y, depth, root)
    hits, total = [0] * 3, [0] * 3
    for i, j in combinations(range(x * y), 2):
        kind = 0 if i // x == j // x else 1 if i % x == j % x else 2
        total[kind] += 1
        a, b, left, top, calls = x, y, 0, 0, 0
        while a * b > 1:
            parts = root if calls == 0 else children(a, b, depth - calls)
            for dx, dy, w, h in parts[:-1]:
                calls += 1
                count = sum(left + dx <= z % x < left + dx + w and
                            top + dy <= z // x < top + dy + h for z in (i, j))
                if count == 1:
                    hits[kind] += 1
                    break
            else:
                dx, dy, a, b = parts[-1]
                left, top = left + dx, top + dy
                continue
            break
    assert tuple(map(Fraction, hits, total)) == rates
    print("Pair checks, hits, classes", sum(total), hits, total)


def pair_rates(x, y, depth, root):
    blocks = []
    parts = root
    while True:
        blocks.extend((w, h) for _, _, w, h in parts[:-1])
        depth -= len(parts) - 1
        _, _, a, b = parts[-1]
        if a * b == 1:
            blocks.append((1, 1))
            break
        parts = children(a, b, depth)
    assert depth == 0 and sum(w * h for w, h in blocks) == x * y
    row = sum(w * h * (w - 1) for w, h in blocks)
    column = sum(w * h * (h - 1) for w, h in blocks)
    both = sum(w * h * (w - 1) * (h - 1) for w, h in blocks)
    return (1 - Fraction(row, x * y * (x - 1)),
            1 - Fraction(column, x * y * (y - 1)),
            1 - Fraction(both, x * y * (x - 1) * (y - 1)))


def projections(old, worst):
    even = Fraction(SIDE - 2, 2 * (SIDE - 1)) ** 2
    tail = factorial_bound() / 24
    sampling = Fraction(SIDE * (SIDE + 1) - 2, 1 << 128)
    debit = Fraction(".0040042001") + M * Fraction("1.919270195e-11") + sampling
    for density in (Fraction(1), Fraction(".99")):
        t = M * Fraction("1.781072417990197") * 32 * density / 333192839
        gross = 1 - upper_exp(t) - 2 * U
        odd = (1 - upper_exp(2 * t)) / 2 - 2 * TMAX**2 * U / (1 - 2 * U)
        values = [odd + a * (gross - odd) - (a - even) * tail - debit for a in (old, worst)]
        assert Fraction(".500087571661") < values[0] < values[1]
        print("Density, outer and full floors", float(density), *map(float, values))


def pair_ceiling():
    checks = 0
    for depth in range(2, 6):
        caps = [1 << j for j in reversed(range(depth))]
        for parts in product(*(range(c + 1) for c in caps)):
            first = sum(parts) + 1 - caps[0]
            if first < caps[1]:
                continue
            relaxed = [first, *caps[1:]]
            assert all(sum(parts[:i]) >= sum(relaxed[:i]) for i in range(1, depth + 1))
            checks += 1
    areas = [SIDE**2 - 2**22, *[1 << i for i in reversed(range(22))], 1]
    assert sum(areas) == SIDE**2 and areas[0] > areas[1]
    scale = 10**10
    collision = sum(s * (isqrt(scale**2 * s) - scale) for s in areas)
    upper = 1 - Fraction(collision, scale * SIDE**2 * (SIDE - 1))
    assert upper < Fraction(".474509")
    print("Capacity checks, pair ceiling", checks, float(upper))


def main():
    for x, y, depth in [(871, 17, 14), (871, 18, 14), (871, 1097, 20),
                        (512, 871, 19), (871, 286, 18), (512, 512, 18)]:
        print("Piece, leaves, depth, visits", (x, y), audit(x, y, depth))
    for x, y, depth in [(1383, 1383, 21), (1383, 2766, 22)]:
        result = audit(x, y, depth)
        assert result == (x * y, depth, x * y - 1)
        print("Arm, leaves, depth, visits", (x, y), result)
    arms = ((0, 0, 1383, 2766), (1383, 0, 1383, 1383), (1383, 1383, 1383, 1383))
    balanced = check(2766, 2766, 23, arms)
    assert balanced == (2766**2, 23, 2766**2 - 1)
    print("Balanced coverage, depth, visits, cached states", balanced, audit.cache_info().currsize)
    small(3, 4, 4, interleave(3, 4, 2, 3, 2))
    small(5, 3, 5, interleave(5, 3, 3, 2, 1))
    row, column, both = pair_rates(2766, 2766, 23, arms)
    worst = min((row + column) / 2, both)
    old = Fraction(3 * 2766, 8 * 2765)
    assert old < worst
    print("Pair recovery rates", row, column, both, worst)
    print("Conditional pair floor, old and new", float(old), float(worst))
    projections(old, worst)
    pair_ceiling()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    main()
