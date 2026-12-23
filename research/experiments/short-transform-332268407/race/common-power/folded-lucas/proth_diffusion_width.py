"""Prove all-length rigidity and odd-label growth for the cap-64 selection system."""

from collections import Counter
from functools import cache
from time import process_time

from flint import ctx

from proth_diffusion_bands import monomials, radix_rows, rank
from proth_diffusion_compose import apply
from proth_diffusion_limit4 import system, window_forms
from proth_diffusion_recode import STATES, TARGET, combine, impose, select, selectors
from proth_diffusion_wide import EXTRA
from proth_diffusion_windows import codes, final_rows, index, leftovers, normalized, transition


def normalizer(equations, size):
    """Express each pivot in free variables, then project a linear form to them."""
    substitutions = [1 << i for i in range(size)]
    for pivot in sorted(equations):
        lower = equations[pivot] ^ (1 << pivot)
        substitutions[pivot] = combine(substitutions[i] for i in monomials(lower))

    def reduce_form(row):
        return combine(substitutions[i] for i in monomials(row))

    return reduce_form


def family(groups):
    """Use both sets of witnesses, leaving the additive constant unconstrained."""
    bands, raw, equations, constant, words, fourth, unknown = system(64, groups)
    target = raw[TARGET]
    size = len(bands)+len(raw)
    before = normalizer(equations, size)
    assert rank(before(row) for word in words for row in word) == 32
    pending = Counter()
    for a, c in unknown:
        pending[c] |= 1 << (a//2)
    remaining = leftovers(pending, 4, EXTRA)
    assert len(remaining) == 97 and len(equations) == 784
    impose(equations, (fourth[key] for key in sorted(remaining)))
    normal = normalizer(equations, size)
    assert len(equations) == 815
    assert normal(target) and not normal(constant)
    assert {normal(r) for word in words for r in word} == {0, normal(target)}
    print("Rank, free bits before target, projected forms", len(equations), size-len(equations),
          sum(map(len, words)))
    mask = select(equations, target)
    active = {key for key, row in bands.items() if row & mask}
    assert len(active) == 147
    reduced = {key: normal(row) for key, row in bands.items()}
    terminal = window_forms(64, reduced, [[s] for s in STATES], 0)
    return final_rows(active), normal(target), terminal


def spans(start, matrices, terminal, target):
    """Span all words of each exact length until the basis stops changing."""
    basis = normalized(start)
    sizes, ranks = [], []
    while True:
        sizes.append(len(basis))
        forms = {apply(row, head) for row in basis for head in terminal}
        ranks.append(rank(forms))
        if ranks[-1] == 1:
            assert forms == {0, target}
        following = normalized(apply(row, matrix) for row in basis for matrix in matrices)
        if following == basis:
            break
        basis = following
    print("Row dimensions, terminal ranks", sizes, ranks)
    return sizes, ranks


def certificate(selected, matrices, end):
    """Check the minimum canonical weight at every length m=j-4 >= 2."""
    @cache
    def digit(rows, d):
        return tuple(apply(apply(row, matrices[d%2]), matrices[d//2]) for row in rows)

    @cache
    def weight(n):
        return n % 4 + 2*weight(n//4) if n else 0

    @cache
    def heads(rows):
        output = {}
        for tail in range(8):
            final = digit(rows, tail % 4)
            bits = [apply(apply(row, matrices[tail//4]), end) for row in final]
            for h in range(64):
                value = sum(((word >> h) & 1) << i for i, word in enumerate(bits))
                if value:
                    output[8*h+tail] = value
        return output

    # From low to high the minimizing suffix is a run of threes, then one, zero.
    shape_edges = {(0, 3): 0, (0, 1): 1, (1, 0): 2}
    start = tuple(selected), 3, False, 0, 0
    states = [start]
    found = {start}
    accepted = set()
    for rows, carry, nonzero, shape, count in states:
        if count == 2:
            for head, value in heads(rows).items():
                total = weight(head)+carry
                if total < 17 or (total == 17 and not nonzero):
                    accepted.add((head, value, total, nonzero, shape))
        for d in (range(4) if count else (1, 3)):
            high, bit = divmod(carry+d, 2)
            phase = shape_edges.get((shape, d), 3)
            child = digit(rows, d), high, nonzero or bit, phase, min(count+1, 2)
            if child not in found:
                found.add(child)
                states.append(child)
    assert accepted == {(h, 255, 17, False, 2) for h in (128, 256)}
    seen = set()
    rows = tuple(selected)
    while rows not in seen:
        seen.add(rows)
        final = digit(digit(rows, 1), 0)
        assert heads(final)[256] == 255
        rows = digit(rows, 3)
    print("Weight states, repeated-three orbit, minimum heads",
          len(states), len(seen), sorted(h for h, *_ in accepted))


def direct_minimum(selected, matrices, end):
    """Use the original subset recursion through the predicted minimum."""
    for j in (6, 7):
        minimum = (17 << (j-4))-3
        words = codes(matrices, selected, end, 2*j-5, 64)
        row = radix_rows(len(words)-1)
        for u in range(1, minimum+1, 2):
            mask = combine(words[v] for v in monomials(row(u)))
            assert mask == (255 if u == minimum else 0)
        print("Direct j, first odd u, mask", j, minimum, mask)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    groups = selectors()
    selected = [sum(1 << index(*s) for s in group) for group in groups]
    matrices = [transition(i) for i in (0, 1)]
    end, target, terminal = family(groups)
    projected = spans(selected, matrices, terminal, target)
    assert projected == ([8, 15, 20, 22], [1, 1, 1, 1])
    full = spans([1 << i for i in range(len(STATES))], matrices, terminal, target)
    assert full == ([342, 123, 65, 40, 29, 23], [178, 63, 26, 13, 6, 1])
    certificate(selected, matrices, end)
    direct_minimum(selected, matrices, end)
    print("CPU seconds", round(process_time()-start, 4))
