"""Common-input support and exact upper-digit cancellations for the 53-band control."""

from collections import Counter
from functools import cache
from time import process_time

from flint import ctx

from proth_diffusion_bands import monomials, radix_rows, rank
from proth_diffusion_boundary import build, zeros
from proth_diffusion_compose import advance_span, apply
from proth_diffusion_contract import L, T, high, response
from proth_diffusion_minproject import FLAT, projection


# q -> (u, j, b, e). The witness has low offsets j*2^(T-5)+e, b*4^(T-5)+e.
WITNESSES = {
    8: (6, 40, 448, 0),
    32: (12, 48, 1280, 0),
    34: (15, 60, 1360, 0),
    35: (15, 60, 1360, 0),
    36: (14, 18, 260, 0),
    37: (15, 60, 1360, 0),
    48: (12, 4, 16, 0),
    64: (8, 0, 0, 0),
    72: (14, 48, 1280, 0),
    76: (14, 18, 260, 0),
    77: (15, 60, 1360, 0),
    80: (12, 0, 0, 1),
    85: (15, 60, 1360, 0),
}


@cache
def paths(x):
    """Enumerate raw upper paths before taking their coefficient parities."""
    if not x:
        return (0,)
    return tuple(d+4*b for d in range(x % 2, x+1, 2) if not d & ~(2*x+1)
                 for b in paths((x-d)//2))


def upper_rows():
    row = radix_rows(341)
    support = []
    for x in range(32):
        odd = {a for a, count in Counter(paths(x)).items() if count % 2}
        assert odd == set(monomials(row(x)))
        support.append(odd)
    return support


def verify_tail(q, support):
    """At the five-digit split the only possible odd upper weight is (2u,4q)."""
    u, j, b, e = WITNESSES[q]
    assert u < 16 and j < 64 and b < 2048 and e in (0, 1)
    candidates = {(x, a) for x in range(2*u+1) for a in support[x]
                  if a <= 4*q and x+2*(4*q-a) <= 2*u}
    assert candidates == {(2*u, 4*q)}
    if q == 8:
        # Ordinary radix-four digits 1,3 have minimum binary weight five.
        assert (j, b, e) == (5*8, 7*64, 0)
    else:
        # Ordinary binary digits give the unique maximum radix-four weight.
        assert b == sum(1 << (2*i) for i in range(6) if j >> i & 1)


def consume(column, reverse, length, x, a):
    assert 0 <= x < 1 << length and 0 <= a < 1 << length
    for i in reversed(range(length)):
        column = apply(column, reverse[2*((x >> i) & 1)+((a >> i) & 1)])
    return column


def check_witnesses(machine, support):
    cols, reverse, goal = machine
    left, _ = advance_span([1], cols, L)
    codes = {}
    for q, (u, j, b, e) in WITNESSES.items():
        verify_tail(q, support)
        # High A equals q*2^(L-8), with one additional leading zero.
        column = zeros(high(reverse, goal, 9, q), reverse[0], L-8)
        codes[q] = response(left, column)
        assert codes[q]
        # In the low L columns the set bits fall into three short windows.
        column = consume(column, reverse, 11, u << 7, b)
        column = zeros(column, reverse[0], L-11-(T+1))
        column = consume(column, reverse, 6, j, 0)
        column = zeros(column, reverse[0], T-6)
        assert consume(column, reverse, 1, e, e) & 1
    assert projection(machine, 4) == (5, 4, len(codes))
    return codes


def grouped(support, codes, k):
    """Group by upper binary weight and unfilled cost at a k-digit split."""
    groups = {}
    admitted = 0
    for q, code in codes.items():
        target = q*4**(k-4)
        for u in range(1 << k):
            for v in support[u]:
                c = target-v
                if c >= 0 and u+2*c < 1 << k:
                    admitted += 1
                    groups[u, c] = groups.get((u, c), 0) ^ code
    return admitted, {key: code for key, code in groups.items() if code}


def children(u, c):
    """Refine the split from R/16 to R/32 by reading one lower digit."""
    return {(2*u+d, 4*c-d) for d in range(4*c+1)
            if not d & ~(2*(2*u+d)+1) and 2*u+d+2*(4*c-d) < 32}


def cancel(support, codes):
    a, b, c, d, e = (codes[q] for q in (8, 36, 48, 64, 80))
    assert b ^ c ^ e == 0 and rank([a, b, c, d, e]) == 4
    assert {q for q in codes if codes[q] == a} == {8, 32, 34, 35, 37, 72, 77, 85}
    assert codes[36] == codes[76]

    admitted, groups = grouped(support, codes, 4)
    assert admitted == 22 and len(groups) == 10
    assert groups[1, 7] == groups[13, 1] == a
    del groups[1, 7], groups[13, 1]
    assert children(1, 7) == children(13, 1) == {(29, 1), (30, 0)}
    expected = {p: a for p in ((2, 4), (3, 3), (3, 5), (5, 1), (6, 0), (7, 1))}
    expected.update({(8, 0): d, (12, 0): a ^ b})
    assert groups == expected and rank(groups.values()) == 3

    refined = {}
    for key, code in groups.items():
        for pair in children(*key):
            refined[pair] = refined.get(pair, 0) ^ code
    result = {p: v for p, v in refined.items() if v}
    assert result == grouped(support, codes, 5)[1] and len(result) == 20
    print("Common witnesses, upper triples, remaining groups, refined groups",
          len(codes), admitted, len(groups), len(result))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    assert L == 2*T+1 and T == 83_048_200
    support = upper_rows()
    codes = check_witnesses(build(FLAT), support)
    cancel(support, codes)
    print("CPU seconds", round(process_time()-start, 4))
