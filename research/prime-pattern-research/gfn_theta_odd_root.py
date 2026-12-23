"""Check two odd-by-odd first queries, every branch and fallback detection."""

from fractions import Fraction
from functools import cache
from itertools import combinations
from math import comb

from gfn_theta_compact_mass import TMAX, U, factorial_bound
from gfn_theta_compact_tree import capacity, pieces
from gfn_theta_nonstrip import children, halve_x, halve_y, interleave, small
from gfn_theta_rectangle_arms_audit import M, upper_exp


SIDE = 2766
FIRST = interleave(SIDE, SIDE, 1743, 2193, 1742)
SECOND = ((0, 0, 1847, 2069), (1847, 0, 919, 2069), (0, 2069, SIDE, 697))


@cache
def small_table():
    return capacity(259, 14)


def cuts(x, y, depth, compact):
    if compact:
        if x > 58:
            return halve_x(x, y)
        if y > 259:
            return halve_y(x, y)
        return pieces(small_table(), x, y, depth)
    if x in (1742, 1743) and y > 9:
        return halve_y(x, y)
    if (x, y) == (SIDE, 697):
        return interleave(x, y, 1742, 553, 441)
    return children(x, y, depth)


def certify(x, y, depth, parts, compact=False):
    area = charged = calls = cost = 0
    for left, top, w, h in parts:
        assert w > 0 and h > 0 and 0 <= left <= x - w and 0 <= top <= y - h
        area += w * h
    assert area == x * y
    for (i, j, w, h), (k, m, a, b) in combinations(parts, 2):
        assert i + w <= k or k + a <= i or j + h <= m or m + b <= j
    for trial, (_, _, w, h) in enumerate(parts, 1):
        queries = min(trial, len(parts) - 1)
        if trial < len(parts):
            charged += w * h
        child_depth, visits = walk(w, h, depth - queries, compact or h == 2069)
        cost = max(cost, visits + charged)
        calls = max(calls, child_depth + queries)
    assert calls <= depth
    return calls, cost


@cache
def walk(x, y, depth, compact):
    assert depth >= 0
    if x * y == 1:
        return 0, 0
    return certify(x, y, depth, cuts(x, y, depth, compact), compact)


def check_root(parts):
    x, y = parts[0][2:]
    assert x % 2 == y % 2 == 1 and max(x, y) < SIDE
    result = certify(SIDE, SIDE, 23, parts)
    assert result == (23, SIDE**2 - 1)
    print("Root and costs", (x, y), result, walk.cache_info().currsize)
    for trial, (_, _, w, h) in enumerate(parts, 1):
        print("Child", w, h, walk(w, h, 23 - min(trial, len(parts) - 1), h == 2069))


def pair_rate(parts):
    blocks = []
    depth = 23
    while True:
        blocks.extend((w, h) for _, _, w, h in parts[:-1])
        _, _, x, y = parts[-1]
        depth -= len(parts) - 1
        if x * y == 1:
            blocks.append((1, 1))
            break
        parts = cuts(x, y, depth, False)
    assert depth == 0 and sum(w * h for w, h in blocks) == SIDE**2
    shared = sum(w * comb(h, 2) + h * comb(w, 2) for w, h in blocks)
    total = sum(comb(w * h, 2) for w, h in blocks)
    same = 2 * SIDE * comb(SIDE, 2)
    rates = (1 - Fraction(shared, same),
             1 - Fraction(total - shared, comb(SIDE**2, 2) - same))
    print("Transposed pair recovery", *rates, *map(float, rates))
    return min(rates)


def slice_floor(take):
    """Unnormalized signed coefficients of (1-z)^take (1+z)^(SIDE-take)."""
    previous, value, total = 0, 1, 1
    equal, other = [], []
    for j in range(SIDE + 1):
        if j <= 10:
            direct = sum((-1)**i * comb(take, i) * comb(SIDE - take, j - i)
                         for i in range(j + 1))
            assert direct == value
        if j:
            gap = SIDE * (total - value) - 2 * (SIDE - take) * total
            assert gap >= 0
            if gap == 0:
                equal.append(j)
            if j != SIDE - 1:
                gap2 = SIDE * (SIDE - 1) * (total - value) - 4 * take * (SIDE - take) * total
                assert gap2 >= 0
                if gap2 == 0:
                    other.append(j)
        numerator = (SIDE - 2 * take) * value - (SIDE - j + 1) * previous
        assert numerator % (j + 1) == 0
        previous, value = value, numerator // (j + 1)
        total = total * (SIDE - j) // (j + 1)
    assert equal == [SIDE - 1] and other == [2] and previous == -1
    return Fraction(SIDE - take, SIDE)


def scores(parts):
    x, y = parts[0][2:]
    pair = pair_rate(parts)
    generic = slice_floor(x) * slice_floor(y)
    better = Fraction(4 * x * y * (SIDE - x) * (SIDE - y), SIDE**2 * (SIDE - 1)**2)
    draws = Fraction(SIDE * (SIDE + 1) - 2, 1 << 128)
    debit = Fraction(".0040042001") + M * Fraction("1.919270195e-11") + draws
    for density in (Fraction(1), Fraction(".99")):
        mass = M * Fraction("1.781072417990197") * 32 * density / 333192839
        gross = 1 - upper_exp(mass) - 2 * U
        odd = (1 - upper_exp(2 * mass)) / 2 - 2 * TMAX**2 * U / (1 - 2 * U)
        third = factorial_bound()
        base = odd + pair * (gross - odd) - debit
        result = base - (pair - generic) * third / 24
        four = base - (pair - better) * third / 24 - better * third / 120
        high = (base - (pair - better) * third / 24
                - (better - generic) * third / ((SIDE - 1) * (SIDE - 2) * (SIDE - 3)))
        assert min(result, four) > Fraction(".500087571661") and high > max(result, four)
        row = (density, generic, better, result, four, high)
        print("Density, generic, low, three nets", *map(float, row))


def main():
    check_root(FIRST)
    scores(FIRST)
    assert small_table.cache_info().currsize == 0
    check_root(SECOND)
    scores(SECOND)
    first_height = SIDE * 719 // (2 * 1742)
    assert 719 - first_height == 149 > capacity(1742, 18)[18][1742] == 144
    small(3, 4, 5, interleave(3, 4, 1, 3, 2))
    small(3, 5, 6, interleave(3, 5, 1, 3, 2))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    main()
