"""Exact sizes and descent certificates for two- and three-way rectangle splits."""

from functools import lru_cache
from itertools import combinations


def inverse(row):
    """Largest index j with row[j] >= x, for every x on the same positive axis."""
    j = len(row)-1
    out = [0]*len(row)
    for x in range(1, len(row)):
        while j and row[j] < x:
            j -= 1
        out[x] = j
    return out


def capacity(size, depth):
    tables = [[0, 1]+[0]*(size-1)]
    zero = [0]*(size+1)
    for d in range(1, depth+1):
        last = tables[-1]
        prev = tables[-2] if d >= 2 else zero
        height = [a+b for a, b in zip(last, prev)]
        width = inverse(height)
        row = [min(size, max(2*a, b+c)) for a, b, c in zip(last, prev, width)]
        transpose = inverse(row)
        result = [max(a, b) for a, b in zip(row, transpose)]
        assert result == inverse(result)
        assert all(x*y <= 1 << d for x, y in enumerate(result))
        tables.append(result)
    return tables


def strip_ranges(tables, x, y, d):
    """All initial strip widths b and their permitted cut rows a."""
    last, prev = tables[d-1], tables[d-2]
    for b in range(max(1, y-prev[x]), y):
        low, high = max(1, x-prev[b]), min(x-1, last[b])
        if low <= high:
            yield b, low, high
        else:
            break


def pieces(tables, x, y, d):
    """Return nonempty rectangles as (top, left, height, width) in query order."""
    assert d and x*y > 1 and y <= tables[d][x]
    if y > 1 and y <= 2*tables[d-1][x]:
        return [(0, 0, x, y//2), (0, y//2, x, y-y//2)]
    if x > 1 and x <= 2*tables[d-1][y]:
        return [(0, 0, x//2, y), (x//2, 0, x-x//2, y)]
    for m, n, transpose in [(x, y, False), (y, x, True)]:
        first = next(strip_ranges(tables, m, n, d), None)
        if first:
            b, a, _ = first
            parts = [(0, 0, a, b), (a, 0, m-a, b), (0, b, m, n-b)]
            if transpose:
                return [(j, i, w, h) for i, j, h, w in parts]
            return parts
    raise AssertionError((x, y, d))


def certify(tables):
    @lru_cache(maxsize=None)
    def check(x, y, d):
        if x*y == 1:
            return 1, 0
        parts = pieces(tables, x, y, d)
        for i, j, h, w in parts:
            assert h > 0 and w > 0 and 0 <= i <= x-h and 0 <= j <= y-w
        for (i, j, h, w), (r, c, u, v) in combinations(parts, 2):
            assert i+h <= r or r+u <= i or j+w <= c or c+v <= j
        total = longest = 0
        for trial, (_, _, h, w) in enumerate(parts, 1):
            calls = min(trial, len(parts)-1)
            assert calls <= d and w <= tables[d-calls][h]
            leaves, further = check(h, w, d-calls)
            total += leaves
            longest = max(longest, calls+further)
        assert total == x*y and longest <= d
        return total, longest

    for x, y, d in [(2766, 718, 21), (2766, 729, 21), (2766, 1383, 22),
                    (1383, 1383, 21), (2766, 2766, 23)]:
        print("Rectangle, depth, leaves, longest", x, y, d, *check(x, y, d))
    print("Distinct certified states", check.cache_info().currsize)


def exhaustive(size, depth):
    """Check both orientations without a capacity inversion or monotonicity shortcut."""
    tables = capacity(size, depth)
    last, prev = {(1, 1)}, set()
    count = 0
    for d in range(1, depth+1):
        reachable = set(last)
        for x in range(1, size+1):
            for y in range(1, size+1):
                for b in range(1, y):
                    if (x, b) in last and (x, y-b) in last:
                        reachable.update([(x, y), (y, x)])
                    if (x, y-b) in prev:
                        for a in range(1, x):
                            if (a, b) in last and (x-a, b) in prev:
                                reachable.update([(x, y), (y, x)])
        prev, last = last, reachable
        for x in range(1, size+1):
            for y in range(1, size+1):
                assert ((x, y) in last) == (y <= tables[d][x])
                count += 1
    print("Exhaustive capacity comparisons", count)
    return tables


def tiny_supports(tables):
    tests = inferred = 0
    for n, m in [(3, 5), (5, 3), (3, 4), (2, 5)]:
        budget = (n*m-1).bit_length()
        assert tables[budget][n] >= m
        for support in range(1, 1 << (n*m)):
            if support.bit_count() % 2 == 0:
                continue
            x, y, d, top, left = n, m, budget, 0, 0
            while x*y > 1:
                options = pieces(tables, x, y, d)
                for idx, (i, j, h, w) in enumerate(options):
                    if idx == len(options)-1:
                        inferred += 1
                        break
                    rectangle = sum(((1 << w)-1) << ((top+i+r)*m+left+j)
                                    for r in range(h))
                    d -= 1
                    if (support & rectangle).bit_count() % 2:
                        break
                x, y, top, left = h, w, top+i, left+j
            assert d >= 0 and (support >> (top*m+left)) & 1
            tests += 1
    assert (3-1).bit_length()+(5-1).bit_length() > (3*5-1).bit_length()
    print("Odd supports and inferred children", tests, inferred)


def main():
    tables = capacity(2766, 23)
    assert [tables[d][x] for d, x in [(21, 2766), (19, 718), (22, 2766),
                                       (21, 1383)]] == [729, 695, 1458, 1458]
    assert max(x for x, y in enumerate(tables[21]) if y >= x) == 1402
    for y, d in [(2766, 23), (718, 21)]:
        options = list(strip_ranges(tables, 2766, y, d))
        print("Width, depth, first, last strip and cut bounds", y, d, options[0], options[-1])
        if d == 23:
            assert (2048, 1742, 2048) in options
            assert options[0] == (2037, 1742, 2048) and options[-1][0] == 2187
        else:
            assert options[0] == (538, 1845, 1859) and options[-1][0] == 544
    certify(tables)
    tiny_supports(exhaustive(12, 8))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    main()
