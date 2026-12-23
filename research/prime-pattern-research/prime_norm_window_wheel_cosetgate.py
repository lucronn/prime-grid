"""Formal binomial ranks, coset returns and two-coordinate monomial gates."""

from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import gcd

from character import jacobi
from prime_norm_window_wheel_mixedsign import prime
from prime_norm_window_wheel_oddsign import insert


@cache
def formal(level, m, j, b):
    """Linear part of the sign of 1-X^j Z^b. Inversion adds a known constant."""
    j %= m
    assert j
    if 2*j > m:
        j, b = m-j, -b
    b %= level
    half = level//2
    bit = 1 << ((j-1)*half+b % half)
    if b < half:
        return bit
    return bit ^ formal(level, m, 2*j, 2*b)


def ranks(level, m, pairs):
    # Having both signs gives the minus column at each index and its double.
    ordinary = set(pairs)
    ordinary.update((2*j, 2*b) for j, b in pairs)
    basis = {}
    for j, b in ordinary:
        insert(basis, formal(level, m, j, b))
    return len(ordinary), len(basis)


def boundary_rank(level, m, pairs):
    # Collapse literal aliases first, then eliminate each returning pair as one edge.
    columns = set()
    for j, b in pairs:
        for k, c in ((j, b), (2*j, 2*b)):
            columns.add((k, c) if 2*k < m else (m-k, -c))
    vertices = {j for j, b in columns if b == 0}
    returns = {j for j, b in columns if b == level//4 and (j, -b) in columns}
    edges = {}
    for j in vertices:
        insert(edges, 1 << j)
    for j in returns:
        a, b = 2*j % m, 4*j % m
        insert(edges, (1 << min(a, m-a)) ^ (1 << min(b, m-b)))
    return len(columns)-len(vertices)-len(returns)+len(edges)


def rectangles():
    counts = Counter()
    for r, u in product(range(4, 7), (3, 9)):
        level = 1 << r
        m = level+u
        cutoff = (m+2)//3
        for width in range(level//8+1):
            for high in range(1, cutoff+1):
                pairs = list(product(range(1, high+1), range(-width, width+1)))
                base, actual = ranks(level, m, pairs)
                assert actual == boundary_rank(level, m, pairs)
                if width == level//8 and high < 4 and actual < base:
                    print("early boundary", level, m, width, high, base, actual)
                    assert m <= 48
                    counts["early"] += 1
                elif high == cutoff or (width == level//8 and high >= 4):
                    assert actual < base, (level, m, width, high)
                    counts["predicted gain"] += 1
                else:
                    assert actual == base, (level, m, width, high, base, actual)
                    counts["no gain"] += 1
    print("rectangle checks", dict(counts))


def gap_rank(level, m, selected):
    total = len(selected)*level
    half = pow(2, -1, m)
    for j in selected:
        k = j
        blocks = level//2
        while blocks:
            k = k*half % m
            if min(k, m-k) in selected:
                total -= blocks
                break
            blocks //= 2
    return total


def complete():
    stats = Counter()
    for r, u in product(range(4, 7), (3, 9)):
        level = 1 << r
        m = level+u
        for mask in range(1, 64):
            selected = {j+1 for j in range(6) if mask & (1 << j)}
            basis = {}
            for j in selected:
                for b in range(level):
                    insert(basis, formal(level, m, j, b))
                    stats["columns"] += 1
            expected = gap_rank(level, m, selected)
            assert len(basis) == expected, (level, m, selected, expected, len(basis))
            stats["sets"] += 1
            stats["loss"] += level*len(selected)-expected
    print("gap rank checks", dict(stats))


def extend(states):
    result = set()
    for state in states:
        proposed = set()
        for (j, b), (k, c) in combinations_with_replacement(state, 2):
            proposed.update(((j+k, b+c), (j-k, b-c), (k-j, c-b)))
        for point in proposed.difference(state):
            result.add(state | {point})
    return result


def differences(state):
    pairs = set()
    for (j, b), (k, c) in combinations(state, 2):
        pair = j-k, b-c
        if pair < (0, 0):
            pair = k-j, c-b
        pairs.add(pair)
    return pairs


def gates():
    states = {frozenset(((0, 0), (1, 0), (0, 1)))}
    for g in range(5):
        if g:
            states = extend(states)
        count = Counter()
        for state in states:
            pairs = differences(state)
            area = max(abs(j*c-k*b) for (j, b), (k, c) in combinations(pairs, 2))
            assert area <= 1 << g
            count["tight"] += area == 1 << g
            mixed = {(j, b) for j, b in pairs if j}
            offsets = {b for j, b in mixed if j == 1}
            if offsets and max(offsets)-min(offsets) == 1 << g:
                count["opposite"] += 1
                count["with j=2"] += any(j == 2 for j, _ in mixed)
            for r in range(max(4, g+2), 7):
                level = 1 << r
                base, actual = ranks(level, level+3, mixed)
                assert base == actual, (r, state, base, actual)
                count["ranks"] += 1
        print("gates, states, checks", g, len(states), dict(count))


def schedule():
    stats = Counter()
    examples = {}
    for r in range(4, 15):
        level = 1 << r
        for u in range(3, 28, 6):
            m = level+u
            n = level*m+1
            label = prime(n)
            x = -pow(3, level//2, n) % n
            z = pow(3, m, n)
            last = pow(z, level//4, n)
            assert last*last % n == pow(3, (n-1)//2, n)
            pair = [(1, -level//4), (2, 0)]
            assert ranks(level, m, pair) == (4, 3)
            values = (x-last, x+last, 1+x*x)
            symbols = [jacobi(v, n) for v in values]
            if any(1 < gcd(v, n) < n for v in values):
                status = "gcd"
            elif 0 in symbols:
                status = "zero"
            elif symbols[0]*symbols[1] != symbols[2]:
                status = "mismatch"
            else:
                status = "pass"
            if label:
                assert status in ("pass", "zero")
            key = ("prime" if label else "composite", status)
            stats[key] += 1
            examples.setdefault(key, (r, u, n, symbols))
    print("schedule", dict(stats))
    print("examples", examples)


if __name__ == "__main__":
    rectangles()
    complete()
    gates()
    schedule()
