"""Exact recovery from a different log branch and a zero terminal count."""

from collections import Counter
from itertools import product
from math import isqrt

from quadratic_line_radius_strip_singular_grid_cmspinzerochild import histories
from quadratic_line_radius_strip_singular_grid_tree_check import square_roots


def count(levels, y, j):
    return levels[j][y % (1 << j)]


def difference(levels, y, j):
    return 2*count(levels, y, j)-count(levels, y, j-1)


def reverse_anchor(levels, anchor, h, end, stats):
    """Recover the count in the other child, modulo 2^(end-h)."""
    assert count(levels, anchor, end) == 0
    split = difference(levels, anchor, h+1)
    total = -split
    for j in range(h+2, end+1):
        delta = difference(levels, anchor, j) % (1 << (end-j+2))
        total -= delta << (j-h-2)
    modulus = 1 << (end-h)
    other = anchor ^ (1 << h)
    assert total % modulus == count(levels, other, h+1) % modulus
    assert difference(levels, other, h+1) == -split
    stats["anchors"] += 1
    stats["wrong sign"] += 2*split % modulus != 0
    return total % modulus


def local_paths(levels, k, lag, logs, stats):
    end = k+1
    r = k-lag-3
    h = r-2
    for root in range(1 << r):
        w = pow(5, root, 1 << (r+2))
        z = (3 << k)+((w+(1 << (h+2))) % (1 << (h+3)))
        assert min(z, (8 << k)-z)**2 > 8 << (2*k)
        anchor = logs[z]
        assert (root ^ anchor) % (1 << (h+1)) == 1 << h
        parent = reverse_anchor(levels, anchor, h, end, stats)
        branch = [(root, parent)]
        for m in range(r, end+1):
            following = []
            for y, previous in branch:
                delta = difference(levels, y, m) % (1 << (end-m+2))
                assert (previous+delta) % 2 == 0
                actual = ((previous+delta)//2) % (1 << (end-m+1))
                assert actual == count(levels, y, m) % (1 << (end-m+1))
                stats["decoded"] += 1
                if m < end:
                    assert difference(levels, y, m+1) % 2 == actual % 2
                    stats["direct circular controls"] += 1
                    following.append((y, actual))
                    following.append((y+(1 << m), actual))
                if m == r:
                    u = difference(levels, anchor, r-1) % 4
                    v = difference(levels, anchor, r) % 4
                    other_bit = difference(levels, anchor, r+1) % 2
                    signed = (delta % 4-u-v)//2
                    assert (signed+other_bit) % 2 == actual % 2
                    stats["omitted cousin errors"] += signed % 2 != actual % 2
            branch = following


def zeros(levels, k, stats):
    end = k+1
    assert levels[end][0] == levels[k][0] == 0
    for h in range(1, k):
        parent = reverse_anchor(levels, 0, h, end, stats)
        for m in range(h+1, end+1):
            for y in range(1 << h, 1 << m, 1 << (h+1)):
                value = parent
                for j in range(h+2, m+1):
                    value = (value+difference(levels, y, j))//2
                assert value % 2 == count(levels, y, m) % 2
                stats["zero branch answers"] += 1


def controls():
    seen = [dict() for _ in range(4)]
    for a, b, c, d in product(range(4), repeat=4):
        u, v, w = (a+b-c-d) % 4, (a-b) % 4, (c-d) % 4
        values = [u, v, w, a % 2]
        assert (a+(w-u-v)//2) % 2 == c % 2
        for i, table in enumerate(seen):
            key = values.copy()
            key[i] %= 1 if i == 3 else 2
            table.setdefault(tuple(key), set()).add(c % 2)
    ambiguous = [sum(len(bits) > 1 for bits in table.values()) for table in seen]
    assert min(ambiguous) > 0
    print("Ambiguous shortened input classes", ambiguous)


def physical():
    k = 166490646
    height = 2*k+3
    assert height % 5 == 0 and pow(2, height, 31**2) % 31 == 1
    assert pow(2, height, 31**2) != 1 and pow(-10, 15, 31) == 30
    lags = (22, 22, 21, 20, 20)
    local = sum(a+7 for a in lags)+24*26
    assert local == 764
    for width, slow, fast in ((2753536, 9.36804, 9.74055), (1180672, 9.28450, 9.62812)):
        h = k-width-3
        calls = k+1-h+sum(k-a-3-(h+1) for a in lags)+24*26
        assert calls == 6*width+518
        error = 2*(width+4)*9/(1 << 27)
        assert error < .5
        seconds = [budget*24*86400 for budget in (slow, fast)]
        print("Width, zero calls, maximal count error", width, calls, error)
        print("Seconds/difference, shared and local",
              [t/calls for t in seconds], [t/local for t in seconds])


if __name__ == "__main__":
    roots = square_roots(isqrt(8 << 24))
    for heights in ((6, 8, 9), (10, 11, 12)):
        totals = Counter()
        for k in heights:
            logs = {pow(5, y, 8 << k): y for y in range(2 << k)}
            for levels in histories(k, roots):
                if k in (6, 11):
                    zeros(levels, k, totals)
                if k >= 8:
                    for lag in range(3):
                        local_paths(levels, k, lag, logs, totals)
        print("Heights", heights, dict(totals))
    controls()
    physical()
