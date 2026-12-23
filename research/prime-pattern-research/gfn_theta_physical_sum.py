"""Integer checks for physical circle angles and their square classes."""

from itertools import combinations, product
from math import isqrt, prod


def v2(n):
    assert n
    return (n & -n).bit_length() - 1


def forms(values):
    a, b, c, d = values
    linear = a + b + c + d, a + b - c - d, a - b + c - d, a - b - c + d
    areas = a * b - c * d, a * c - b * d, b * c - a * d
    return linear, areas


def check_identity(values, H):
    squares = [v * v for v in values]
    e1 = sum(squares)
    e2 = sum(x * y for x, y in combinations(squares, 2))
    e3 = sum(x * y * z for x, y, z in combinations(squares, 3))
    A = prod(values)
    linear, areas = forms(values)
    assert prod(linear) == e1 * e1 - 4 * e2 + 8 * A
    assert prod(areas) == e3 - A * e1
    proposed = H * H * A + 1 + H * e1 // 2
    actual = prod(1 + H * x for x in squares)
    assert 4 * (proposed**2 - actual) == H * H * (prod(linear) - 4 * H * prod(areas))
    return proposed, actual


def margins(s, k, smallest, largest):
    """Use conservative integer log bounds, including at target size."""
    bits = largest.bit_length()
    h = s * k
    low = h + k * (smallest.bit_length() - 1)
    high = h + k * bits
    assert k == 1 << v2(k) and k >= 2
    gap_slack = [2 * h - 2 - (r * high - 2 * low + r - 1) for r in (2, 3)]
    gap_slack.append(4 * h - 2 - max(4 * high - 2 * low + 4, 2 * high + 2))
    pair_bound = bits + v2(k) + 1
    gap_slack.append(2 * h + 2 - (high - h + 2 + 3 * pair_bound))
    assert min(gap_slack) >= 0
    print("s, k, margins:", s, k, gap_slack)
    return pair_bound


def small_board(s, k):
    left, right = (11, 13, 17, 19), (3, 5, 7, 9)
    cells = [x * y for x, y in product(left, right)]
    assert len(cells) == len(set(cells))
    bound = margins(s, k, min(cells), max(cells))
    H = 1 << (2 * s * k)
    counts = []
    for r in range(1, 5):
        count = 0
        for group in combinations(cells, r):
            values = [d**k for d in group]
            norms = [1 + H * u * u for u in values]
            N = prod(norms)
            root = isqrt(N)
            assert root**2 < N
            leading = prod(values) << (r * s * k)
            if r in (2, 3):
                assert (leading + 1)**2 < N < (leading + H // 2 - 1)**2
            if r == 4:
                proposed, actual = check_identity(values, H)
                assert actual == N and (proposed**2 - N) % H**2 == 0
                assert leading < proposed < leading + H**2 // 4
                assert leading**2 < N < (leading + H**2 // 4)**2
                linear, areas = forms(values)
                assert max(v2(a - b) for a, b in combinations(linear, 2)) <= bound
                assert prod(linear) or prod(areas)
                assert prod(linear) != 4 * H * prod(areas)
            count += 1
        counts.append(count)

    small_gaps = 0
    rectangles = 0
    for xs, ys in product(combinations(left, 2), combinations(right, 2)):
        values = [(x * y)**k for x, y in product(xs, ys)]
        proposed, N = check_identity(values, H)
        assert not prod(forms(values)[1])
        assert (proposed - 2)**2 != N < proposed**2
        small_gaps += (proposed - 2)**2 < N
        rectangles += 1
    print("distinct groups, axis rectangles, gaps below two:", counts, rectangles, small_gaps)
    return small_gaps


def controls():
    assert (4**2 + 1) * (268**2 + 1) == (17 * 65)**2
    assert (1 + 4**2) * (1 + 268**2) == (1 + 4 * 268)**2 + (268 - 4)**2
    # A common rational 3-4-5 rotation leaves a nonconstant direction
    # unchanged relative to each separately normalized endpoint.
    for x in (2, 12, 32):
        a, b = 3 - 4 * x, 4 + 3 * x
        assert a % 5 == b % 5 == 0
        assert a * a + b * b == 25 * (1 + x * x)
        assert (a + b * x, b - a * x) == (3 * (1 + x * x), 4 * (1 + x * x))
    for values in ((1, 1, 3, 3), (1, 3, 5, 7), (1, 3, 5, 15)):
        proposed, actual = check_identity(values, 1 << 16)
        assert (proposed**2 == actual) == (len(set(values)) == 2)
    print("repetition, equal sum, equal product and shared-angle controls passed")


def cover_bound(side, survivors):
    cells = side**2
    maximum = (side + isqrt(cells * (4 * side - 3))) // 2
    assert maximum * (maximum - side) <= cells * (side - 1)
    assert (maximum + 1) * (maximum + 1 - side) > cells * (side - 1)
    for n in (cells, survivors):
        print("cells, relative classes, maximum, tables:", n, n * (n - 1) // 2,
              maximum, (n + maximum - 1) // maximum)


if __name__ == "__main__":
    margins(44, 1 << 21, 409237 * 96509, 444557 * 104803)
    assert sum(small_board(16, k) for k in (2, 4, 8)) > 0
    controls()
    cover_bound(2766, 6664809)
