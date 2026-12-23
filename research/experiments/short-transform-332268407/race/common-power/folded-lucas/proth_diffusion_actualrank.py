"""Rank after imposing the tail polynomial, and a sparse high-column restriction."""

from functools import cache
from math import comb
from time import process_time

from flint import ctx

from proth_diffusion_bands import monomials, radix_rows, rank
from proth_diffusion_bandinverse import MASKS
from proth_diffusion_boundary import N, build, shorter_mask
from proth_diffusion_compose import advance_span, apply, raw
from proth_diffusion_slope import direct


def control(cols, reverse, goal, n, short):
    """Join the machine to the exact polynomial using partial words from both ends."""
    cut = n//2
    size = 1 << cut
    limit = (29 << n)//48
    row = radix_rows(limit)

    @cache
    def left(x, a):
        v = 1
        for i in range(cut):
            v = apply(v, cols[2*(x >> i & 1)+(a >> i & 1)])
        return v

    @cache
    def right(x, a):
        v = goal
        for i in reversed(range(n-cut)):
            v = apply(v, reverse[2*(x >> i & 1)+(a >> i & 1)])
        return v

    weighted = {}
    unweighted = {}
    ids = {}
    count = 0
    for x in range(limit+1):
        for a in monomials(row(x)):
            low = x % size, a % size
            high = x//size, a//size
            idx = ids.setdefault(high, len(ids))
            unweighted[low] = unweighted.get(low, 0) ^ (1 << idx)
            if (left(*low) & right(*high)).bit_count() % 2:
                weighted[low] = weighted.get(low, 0) ^ (1 << idx)
                count += 1
    left.cache_clear()
    right.cache_clear()
    correction = 1
    if short:
        correction ^= raw(n+4, -1) ^ (len(direct(25+(1 << (n+4)))) % 2)
    inputs = MASKS[49] if short else MASKS[29]
    assert (count+correction) % 2 == sum(raw(n+4, h) for h in inputs) % 2
    print("m, active, D rank, product rank", n+4, count,
          rank(unweighted.values()), rank(weighted.values()))


def graph(cols, reverse, goal):
    """Read high A words through floor(2^L/3) with high x zero."""
    length = N//2
    left, _ = advance_span([1], cols, length)
    root = apply(goal, reverse[0]), True
    states = [root]
    index = {root: 0}
    edges, finals = [], []
    for v, tight in states:
        row = []
        # The upper bound has a leading zero, repeated 01 and a trailing zero.
        for symbol in range(2 if tight else 4):
            nxt = apply(apply(v, reverse[symbol//2]), reverse[symbol % 2])
            if nxt:
                dest = nxt, tight and symbol == 1
                if dest not in index:
                    index[dest] = len(states)
                    states.append(dest)
                row.append(index[dest])
        edges.append(row)
        outputs = []
        for symbol in range(1 if tight else 2):
            w = apply(v, reverse[symbol])
            outputs.append(sum(((p & w).bit_count() % 2) << i
                               for i, p in enumerate(left)))
        finals.append(outputs)
    return edges, finals


def projection(cols, reverse, goal):
    assert N % 4 == 3
    steps = N//4
    edges, finals = graph(cols, reverse, goal)
    counts = [sum(bool(z) for z in row) for row in finals]
    values = []
    groups = {0}
    for _ in range(len(edges)+11):
        values.append(counts[0])
        counts = [sum(counts[k] for k in row) for row in edges]
        groups = {k for a in groups for k in edges[a]}
    assert groups == {k for a in groups for k in edges[a]} and len(edges)+11 < steps
    codes = {z for a in groups for z in finals[a] if z}
    print("States, nonzero response columns, rank", len(edges), len(codes), rank(codes))

    # The sixth difference also obeys a recurrence of order at most len(edges).
    diff = values[5:]
    coefficients = []
    for _ in range(6):
        coefficients.append(diff[0])
        diff = [b-a for a, b in zip(diff, diff[1:])]
    assert len(diff) == len(edges) and not any(diff)
    result = sum(c*comb(steps-5, i) for i, c in enumerate(coefficients))
    print("Binomial coefficients, nonzero high words", coefficients, result)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    for short in (False, True):
        machine = build(shorter_mask()) if short else build()
        print("Terms", 29 if short else 33)
        projection(*machine)
        for n in (5, 7, 9, 11, 13):
            control(*machine, n, short)
    print("CPU seconds", round(process_time()-start, 4))

