"""A six-label obstruction to jointly cancelling the j=3 and j=4 windows."""

from collections import Counter
from functools import cache
from itertools import product
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_bridge import certificates
from proth_diffusion_recode import (
    PRIMES, TARGET, certified, children, combine, impose, parity, profiles,
    projections, reduce_row, select, selectors, short_labels,
)
from proth_diffusion_windows import codes, final_rows, index, leftovers, transition


WITNESS = ((1, 3), (1, 21), (1, 56), (1, 80), (1, 255), (15, 105))
FIXED = (
    3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71,
    73, 79, 83, 89, 97, 101, 103, 107, 131, 239, 311, 353, 379, 383, 421, 439,
    467, 499, 509, 607, 631, 727, 733, 937, 1249, 1571, 2179, 2621, 3187, 3823,
    4943, 6133, 6691, 7213, 9929, 10427, 17443, 21617, 30643, 32429, 32713,
    38377, 43997, 63743, 68099, 82499, 124171, 151121, 180413, 314299, 367849,
    2067061, 6246181, 9717223, 14494111, 31479619, 74140889, 221011717,
)


def window_forms(cap, bands, groups, steps):
    """Evaluate the last steps with the full v added to the first carry."""
    @cache
    def response(n, q, k, epsilon, d):
        if n:
            return combine(response(n-1, *state) for state in children(q, k, epsilon, d))
        p = 2*q+k
        row = 0
        for s in range((cap-d)//14+1):
            if s & ~(q+2*s):
                continue
            for r in range((cap-d-14*s)//3+1):
                if not r & ~(p+2*r+4*s):
                    row ^= bands.get((d+3*r+14*s, d-p-epsilon+r+10*s), 0)
        return row

    words = [[combine(response(steps, q, k, ep, d+v) for q, k, ep, d in group)
              for group in groups] for v in range((cap << steps)+1)]
    response.cache_clear()
    return words


def minimal(forms, target):
    """Allow zero padding and test every decomposition using at most 1+2+2 terms."""
    singles = set(forms) | {0}
    pairs = {x ^ y for x in singles for y in singles}
    for x in singles:
        assert not any(target ^ x ^ y in pairs for y in pairs)
    print("Distinct nonzero forms, witness length", len(singles)-1, len(WITNESS))


def base_system(cap, groups, width=8):
    """Keep only the raw profiles and the low-weight prefix constraints."""
    pairs = [(d, e) for d in range(1, cap+1) for e in range((d+2)//3, d+1)]
    labels = [key for key in product((1, 3, 5, 7), range(1, cap+1))
              if key == TARGET or certified(*key)]
    bands = {key: 1 << i for i, key in enumerate(pairs)}
    raw = {key: 1 << (i+len(bands)) for i, key in enumerate(labels)}
    equations = {}
    rows, constant = profiles(cap, bands, raw)
    impose(equations, rows.values())
    third = projections(cap, bands, groups, equations, width)
    return bands, raw, equations, constant, third


def system(cap, groups):
    """Return the equations before suppressing the uncertified j=4 labels."""
    bands, raw, equations, constant, third = base_system(cap, groups)
    impose(equations, (row for key, row in short_labels(cap, third).items()
                       if not certified(*key, short=True)))
    print("Cap, bands, raw labels, initial rank", cap, len(bands), len(raw), len(equations))
    words = window_forms(cap, bands, groups, 3)
    # short_labels takes half the largest v, here 8*cap.
    fourth = short_labels(4*cap, words)
    available = Counter()
    for a, c in fourth:
        available[c] |= 1 << (a//2)
    unknown = leftovers(available, 4)
    return bands, raw, equations, constant, words, fourth, unknown


def check(cap, groups):
    bands, raw, equations, constant, words, fourth, unknown = system(cap, groups)
    pivots = sorted(equations, reverse=True)

    def normal(row):
        for i in pivots:
            if row >> i & 1:
                row ^= equations[i]
        return row

    target = normal(raw[TARGET])
    assert target
    forms = {key: normal(fourth[key]) for key in unknown}

    if cap == 42:
        correction = normal(constant)
        assert correction and correction != target
        assert Counter(forms.values()) == {0: 27, target: 29, correction: 20,
                                           target ^ correction: 25}
        # Cross-check the selected 96-band formula with the word matrices.
        chosen = equations.copy()
        impose(chosen, [constant])
        mask = select(chosen, raw[TARGET])
        active = {key for key, variable in bands.items() if mask & variable}
        assert len(active) == 96
        selected = [sum(1 << index(*state) for state in group) for group in groups]
        matrix = codes([transition(0), transition(1)], selected, final_rows(active), 3, cap)
        assert matrix == [sum(parity(mask & row) << i for i, row in enumerate(word))
                          for word in words]
        assert sum(parity(mask & row) for row in forms.values()) == 54
        print("Unresolved labels with constant zero and one", 54, 49)
    else:
        assert combine(forms[key] for key in WITNESS) == target
        minimal(forms.values(), target)
        print("Forced XOR", WITNESS)

    impose(equations, (fourth[key] for key in unknown))
    assert not reduce_row(equations, raw[TARGET])
    print("Rank after suppressing unresolved labels", len(equations))
    assert len(equations) == {42: 456, 64: 816}[cap]


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    assert tuple(PRIMES) == FIXED
    assert all(fmpz(p).is_prime() for p in FIXED)
    certificates()
    groups = selectors()
    for cap in (42, 64):
        check(cap, groups)
    print("CPU seconds", round(process_time()-start, 4))
