"""Check actual radix-four support and the first surviving 59-band tail."""

from collections import Counter
from functools import cache
from math import comb
from time import process_time

from flint import ctx

from proth_diffusion_bands import monomials, radix_rows, rank
from proth_diffusion_boundary import N, build, fixed_length, small_hits, zeros
from proth_diffusion_compose import advance_span, apply, coordinates
from proth_diffusion_minproject import FLAT, QUADRATIC, projection

L = N//2
T = L//2


def high(reverse, goal, size, word):
    for j in reversed(range(size)):
        goal = apply(goal, reverse[word >> j & 1])
    return goal


def response(left, column):
    return sum(((row & column).bit_count() % 2) << i for i, row in enumerate(left))


def ordinary(machine, left):
    """Construct a legal minimum-weight representation for each accepted high word."""
    _, reverse, goal = machine

    @cache
    def edges(column, room, pending):
        out = []
        for r in range(4):
            if pending and r == 3:
                continue
            digit = r+4*pending-int(r == 2)
            if digit >= 2*room:
                continue
            new = high(reverse, column, 2, r)
            if new:
                out.append((new, min(7, 2*room-digit), r == 2))
        return out

    @cache
    def endings(column, room, pending):
        out = []
        for bit in (0, 1):
            if 3*bit+4*pending < 2*room:
                code = response(left, apply(column, reverse[bit]))
                if code:
                    out.append(code)
        return out

    # Materialize the reachable graph, then certify a polynomial by finite differences.
    root = (apply(goal, reverse[0]), 1, False)
    states = [root]
    seen = {root}
    for state in states:
        for child in edges(*state):
            if child not in seen:
                states.append(child)
                seen.add(child)
    counts = Counter({root: 1})
    values = []
    for _ in range(len(states)+14):
        values.append(sum(len(endings(*s))*n for s, n in counts.items()))
        new = Counter()
        for state, multiplicity in counts.items():
            for child in edges(*state):
                new[child] += multiplicity
        counts = new

    assert set(counts) == {child for state in counts for child in edges(*state)}
    assert T > len(values)
    responses = {code for state in counts for code in endings(*state)}
    diff = values[10:]
    coefficients = []
    for _ in range(4):
        coefficients.append(diff[0])
        diff = [b-a for a, b in zip(diff, diff[1:])]
    assert len(diff) == len(states) and not any(diff)
    total = sum(c*comb(T-10, i) for i, c in enumerate(coefficients))
    print("Ordinary witness graph, differences, words", len(states), coefficients, total)
    return len(responses), rank(responses), total


def carry_profile(digits, limit, prior):
    """Read ordinary digits downwards and retain all unresolved carries up to limit."""
    states = {(0, 0, prior)}
    for index, r in enumerate(digits):
        unit = 1 << (len(digits)-index-1)
        following = set()
        for cost, carry, weight in states:
            available = r+4*carry
            for below in range(min(available, (limit-cost)//unit)+1):
                digit = available-below
                x = 2*weight+digit
                if digit & ~(2*x+1):
                    continue
                following.symmetric_difference_update(((cost+below*unit, below, x),))
        states = following
    return states


def exceptional(machine, left):
    """Verify the additional high words containing the pair 23."""
    _, reverse, goal = machine
    for block, limit, weight in (((2, 3, 3), 8, 25),
                                 ((2, 3, 0, 0), 22, 50),
                                 ((2, 3, 2, 0), 26, 58)):
        for previous in (1, 3):
            for prior in range(64):
                result = carry_profile((previous,)+block, limit, prior)
                expected = ((2*prior+previous) << len(block))+weight
                assert result == {(limit, 0, expected)}

    def step(column, r):
        return high(reverse, column, 2, r)

    # After the leading zero and three radix-four digits 011, every 3 loops.
    head = high(reverse, goal, 7, 5)
    assert step(head, 3) == head
    after = step(step(head, 2), 3)
    assert step(after, 3) == after
    assert response(left, apply(after, reverse[1]))
    tails = {after, step(after, 2)}
    assert all(step(v, 0) in tails for v in tails)
    assert all(response(left, apply(v, reverse[0])) for v in tails)
    return (T-4)*(T-3)


def triangle(cols, length, columns, expected):
    """Check every x <= A in the given word length, with A<4 handled directly."""
    def update(flags, pos, x, a):
        large, larger = flags
        return large or (pos >= 2 and a), larger if x == a else x > a

    rows = fixed_length(cols, length, update, 2, (False, False))[True, False]
    for v in columns:
        assert not any((row & v).bit_count() % 2 for row in rows)
        assert small_hits(cols, v, length) == expected
    print("Low dimension, exceptional low hits", len(rows), expected)


def rank_witness(machine, left, k, expected):
    """Separate the high word R/4^k from all its predecessors."""
    _, reverse, goal = machine
    seed = high(reverse, goal, 2*k+1, 0)
    below, _ = advance_span([seed], reverse[:2], L-2*k)
    target = zeros(high(reverse, goal, 2*k+1, 1), reverse[0], L-2*k)
    codes = [response(left, v) for v in below]
    assert rank(codes) == expected
    assert rank(codes+[response(left, target)]) == expected+1
    print("Leading x bit, ranks before and at target", L-k, expected, expected+1)
    return target


def starting_point(machine, left):
    cols, reverse, goal = machine
    seeds = [high(reverse, goal, 7, i) for i in range(3)]
    early, _ = advance_span(seeds, reverse[:2], L-6)
    assert len(early) == 1
    triangle(cols, L, early, [])

    target = rank_witness(machine, left, 2, 3)
    # x = 2^(L-2)+y and A = 4^(L-2)+a. Both y and a are below 2^(L-5).
    tail = apply(apply(target, reverse[0]), reverse[2])
    triangle(cols, L-5, [zeros(tail, reverse[0], 3)], [(1, 1), (2, 2)])
    print("Leading x bit, exponent of offset range, rank exponent", L-2, T-2, T+1)

def controls(machine, size, row):
    """Group the actual polynomials and compare small parities to a direct scan."""
    cols, reverse, goal = machine
    width = 1 << size
    mask = (1 << width)-1
    vectors, pivots, codes = [], {}, []
    for h in range(width//3+1):
        column = high(reverse, goal, size+1, h)
        codes.append(coordinates(column, vectors, pivots))
    groups = [[] for _ in vectors]
    supported = 0
    for x in range(width):
        poly = row(x)
        supported |= poly
        current = [0]*len(vectors)
        for h, code in enumerate(codes):
            if code:
                part = (poly >> (h*width)) & mask
                for i in monomials(code):
                    current[i] ^= part
        for matrix, value in zip(groups, current):
            matrix.append(value)

    def read(x, a, length):
        v = 1
        for _ in range(length):
            v = apply(v, cols[2*(x % 2)+a % 2])
            x //= 2
            a //= 2
        return v

    if size <= 5:
        direct = sum((read(x, a, 2*size+1) & goal).bit_count()
                     for x in range(width) for a in monomials(row(x))) % 2
        grouped = sum((read(x, a, size) & v).bit_count()
                      for v, matrix in zip(vectors, groups)
                      for x, value in enumerate(matrix) for a in monomials(value)) % 2
        assert direct == grouped
        print("Direct and grouped parity", size, direct)
    actual = [code for h, code in enumerate(codes)
              if code and ((supported >> (h*width)) & mask)]
    stacked = rank(value for matrix in groups for value in matrix)
    joined = rank(sum(a << (width*i) for i, a in enumerate(values))
                  for values in zip(*groups))
    print("L, supported words, column rank, stacked rank, joined rank",
          size, len(actual), rank(actual), stacked, joined)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    assert N == 4*T+3 and T == 83_048_200
    original = build()
    left, _ = advance_span([1], original[0], L)
    assert projection(original, 3)[:2] == ordinary(original, left)[:2] == (21, 8)
    quad = build(QUADRATIC)
    left, _ = advance_span([1], quad[0], L)
    classes, dimension, count = ordinary(quad, left)
    extra = exceptional(quad, left)
    assert count == 6_897_004_187_625_611
    assert (classes, dimension, count+extra) == projection(quad, 6)
    print("Extra words, exact total", extra, count+extra)
    starting_point(quad, left)
    flat = build(FLAT)
    left, _ = advance_span([1], flat[0], L)
    assert ordinary(flat, left) == projection(flat, 4) == (5, 4, 13)
    rank_witness(flat, left, 1, 7)
    row = radix_rows((4**9-1)//3)
    for machine in (original, quad, flat):
        print("Machine size", len(machine[0][0]))
        for size in (3, 4, 5, 7, 8, 9):
            controls(machine, size, row)
    print("CPU seconds", round(process_time()-start, 4))
