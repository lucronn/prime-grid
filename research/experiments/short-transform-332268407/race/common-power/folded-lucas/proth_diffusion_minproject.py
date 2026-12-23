"""Four-row identities chosen to compress the projected high-word counts."""

from collections import Counter
from functools import cache
from math import comb
from time import process_time

from flint import ctx

from proth_diffusion_bands import blocks, monomials, radix_rows, rank
from proth_diffusion_boundary import N, build
from proth_diffusion_compose import advance_span, apply
from proth_diffusion_fourmask import FACTORS, column, open_or_known, representative
from proth_diffusion_highdigits import stripped
from proth_diffusion_scalar import check_zero
from proth_diffusion_slope import direct
from proth_eta import EXPONENT

# Keys of the ordinary unrestricted B[d,e] variables.
SUPPORT = {
    12: (12,),
    13: (12,),
    14: (12,),
    15: (13,),
    16: (13, 15, 16),
    17: (14,),
    18: (14, 15, 16, 18),
    19: (14,),
    20: (14, 16),
    21: (17, 18, 21),
    22: (16, 17, 20, 21),
    23: (17, 19, 21, 22),
    24: (19, 20, 22, 23),
    25: (19, 20, 21, 23),
    26: (21, 22, 23, 25, 26),
    27: (23, 24, 27),
    28: (22, 24, 26, 28),
    29: tuple(range(21, 30)),
}
CUBIC = {(d, e) for d in SUPPORT for e in SUPPORT[d]}
HEIGHTS = {
    1: (19, 26, 27, 28, 29),
    3: (4, 6, 7, 9, 12, 16, 18),
    5: (1, 5, 6, 7, 9, 10),
    7: (1, 2, 3, 4),
}

QUADRATIC_SUPPORT = {
    7: (6,),
    10: (7,),
    12: (9, 10),
    13: (12, 13),
    14: (10, 11, 14),
    15: (11, 13),
    16: (13, 14, 15),
    17: (12, 16),
    18: (13, 18),
    19: (13, 14, 16, 19),
    20: (14, 15, 17, 18, 19),
    21: (15, 16, 18, 19, 20),
    22: (18, 20),
    23: (18, 19, 20),
    24: (18, 20),
    25: (20, 25),
    26: (20, 24),
    27: (23, 24, 27),
    28: (22, 24, 26, 28),
    29: (21, 22, 23, 24, 25, 26, 27, 28, 29),
}
QUADRATIC = {(d, e) for d in QUADRATIC_SUPPORT for e in QUADRATIC_SUPPORT[d]}
QUADRATIC_HEIGHTS = {
    1: (21, 25, 27, 28, 29),
    3: (2, 7, 10, 14, 17, 18),
    5: (1, 2, 5, 7, 9, 10, 11),
    7: (1, 2, 3),
}

FLAT_SUPPORT = {
    14: (13,),
    15: (14,),
    16: (14, 15),
    17: (14,),
    18: (15, 17),
    19: (16, 17, 19),
    20: (15, 18, 19),
    21: (16, 18, 19, 20, 21),
    22: (16, 18, 21),
    23: (18, 20, 21, 22),
    24: (18, 19, 22),
    25: (19, 21, 22, 25),
    26: (20, 22, 24, 25, 26),
    27: (21, 22, 23, 26, 27),
    28: (23, 25, 27),
    29: (22, 23, 24, 25, 26, 27, 28, 29),
}
FLAT = {(d, e) for d in FLAT_SUPPORT for e in FLAT_SUPPORT[d]}
FLAT_HEIGHTS = {
    1: (5, 14, 17, 19, 21, 25, 26, 27, 29),
    3: (3, 6, 11, 13, 14, 19, 21),
    5: (5, 6, 9, 10, 13),
    7: (5,),
}

# Indexed by (a,h), with a²+h*2^m the raw input.
EXTRA_FACTORS = {
    (1, 14): 11, (1, 19): 3, (1, 26): 7, (1, 27): 32713, (1, 28): 3,
    (3, 2): 5, (3, 3): 3, (3, 4): 59, (3, 6): 3, (3, 7): 5, (3, 10): 367849,
    (3, 12): 3, (3, 14): 107, (3, 16): 11, (3, 18): 97,
    (5, 2): 13, (5, 6): 67, (5, 10): 3, (7, 2): 5, (7, 4): 3,
}
MASKS = ((CUBIC, HEIGHTS), (QUADRATIC, QUADRATIC_HEIGHTS), (FLAT, FLAT_HEIGHTS))


def labels(heights):
    return {(a, h) for a, group in heights.items() for h in group}


def factors():
    needed = {(1, 1), (3, 1), (5, 1)}
    for _, heights in MASKS:
        needed.update(labels(heights))
    # 9+9*2^m has odd valuation at three.
    assert (9+9*pow(2, EXPONENT, 81)) % 81 in (27, 54)
    needed -= {(1, 29), (7, 5), (3, 9)}
    for a, h in needed:
        p = EXTRA_FACTORS.get((a, h), FACTORS[a].get(h))
        check_zero(lambda mod: (a*a+h*pow(2, EXPONENT, mod)) % mod, p)
    print("Certified auxiliary zeroes", len(needed)+1)


def check_identities():
    """Prove the masks via the finite first-digit expansion of each side."""
    selectors = [labels(heights) for _, heights in MASKS]
    selected = [set() for _ in MASKS]
    for q in range(60):
        for d in range(max(1, 7*q//2), 30+max(1, 3*q)):
            for epsilon in (0, 1):
                e = d-q-epsilon
                if not 1 <= e <= d <= 3*e:
                    continue
                values = {a: column(a, d, epsilon, q) for a in (1, 3, 5, 7)}
                for bits, mask in zip(selected, selectors):
                    if sum(values[a] >> h & 1 for a, h in mask) % 2:
                        bits.add((d, epsilon, q))

    known = (
        {(2, 1, 0), (3, 0, 1), (4, 1, 1), (29, 1, 8)},
        {(4, 1, 1), (15, 1, 4), (29, 1, 8)},
        {(2, 1, 0), (3, 0, 1), (3, 1, 1), (4, 1, 1)},
    )
    for (bands, heights), bits, ones in zip(MASKS, selected, known):
        for d, e in bands:
            for i, j, q in stripped(d, e):
                bits.symmetric_difference_update(((i, i-j-q, q),))
        unresolved = set()
        for p in bits:
            if open_or_known(*p) is None:
                unresolved.symmetric_difference_update((representative(*p),))
        assert not unresolved
        assert {p for p in bits if open_or_known(*p) == 1} == ones
        assert sum(h in (2, 8, 18) for _, h in labels(heights)) % 2 == 0
        print("Bands, profiles in difference, known ones", len(bands), len(bits), len(ones))


def controls(m):
    base = 1 << (m-4)
    limit = 29*base//3
    row = radix_rows(limit)
    odd = set()
    for x in range(1, limit+1):
        for a in monomials(row(x)):
            if 4*a-x > 29*base:
                break
            pair = blocks(x, a, base)
            if pair:
                odd.symmetric_difference_update((pair,))

    @cache
    def raw(a, h):
        return len(direct(a*a+(h << m))) % 2

    for bands, heights in MASKS:
        bit = len(odd & bands) % 2
        if bands == QUADRATIC:
            bit ^= 1 ^ raw(3, 1) ^ raw(5, 1)
        else:
            bit ^= raw(1, 1) ^ raw(5, 1)
        if m % 2 == 0:
            bit ^= sum(h in (1, 4, 9, 16, 25) for _, h in labels(heights)) % 2
        assert bit == sum(raw(a, h) for a, h in labels(heights)) % 2
    print("Direct two-square checks", m, len(MASKS))


@cache
def heads(k):
    width = 1 << k
    row = radix_rows((width*width-1)//3)
    return sorted({h for x in range(width) for a in monomials(row(x))
                   for h in range(2*a, 2*a+width-x)})


def projection(machine, k):
    """For upper x zero, restrict the first 2k+1 cost bits and count continuations."""
    cols, reverse, goal = machine
    left, _ = advance_span([1], cols, N//2)
    valid = heads(k)
    states = []
    index = {}

    def add(v, tight):
        key = v, tight
        if key not in index:
            index[key] = len(states)
            states.append(key)
        return index[key]

    initial = Counter()
    for prefix in valid:
        v = goal
        for i in reversed(range(2*k+2)):
            v = apply(v, reverse[prefix >> i & 1])
        if v:
            initial[add(v, prefix == valid[-1])] += 1
    edges, codes = [], []
    for v, tight in states:
        row = []
        for symbol in range(3 if tight else 4):
            after = apply(apply(v, reverse[symbol//2]), reverse[symbol % 2])
            if after:
                row.append(add(after, tight and symbol == 2))
        edges.append(row)
        codes.append(sum(((x & v).bit_count() % 2) << i for i, x in enumerate(left)))

    # Track the count vector and its consecutive backward differences.
    history = [[initial[i] for i in range(len(states))]]
    for t in range(1, 40):
        counts = [0]*len(states)
        for i, destinations in enumerate(edges):
            for j in destinations:
                counts[j] += history[0][i]
        current = [counts]
        for old in history:
            current.append([a-b for a, b in zip(current[-1], old)])
            if not any(current[-1]):
                break
        history = current
        if not any(history[-1]):
            break
    else:
        raise AssertionError("No vanishing difference")
    active = {i for i, n in enumerate(history[0]) if n}
    assert active == {j for i in active for j in edges[i]}
    responses = {codes[i] for i in active if codes[i]}
    coeffs = [sum(n for n, code in zip(row, codes) if code) for row in history[:-1]]
    distance = N//4-k-t
    count = sum(comb(distance+i-1, i)*c for i, c in enumerate(coeffs))
    print("Top levels, graph size, stabilization, differences", k, len(states), t, coeffs)
    print("Columns, rank, nonzero high words", len(responses), rank(responses), count)
    return len(responses), rank(responses), count


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    factors()
    check_identities()
    for m in (11, 12):
        controls(m)
    assert projection(build(CUBIC), 0) == (31, 8, 5345981047501376102576866)
    quad = build(QUADRATIC)
    assert projection(quad, 4) == (15, 8, 55176025528377644)
    assert projection(quad, 6) == (13, 8, 13794007129528223)
    assert projection(build(FLAT), 4) == (5, 4, 13)
    print("CPU seconds", round(process_time()-start, 4))
