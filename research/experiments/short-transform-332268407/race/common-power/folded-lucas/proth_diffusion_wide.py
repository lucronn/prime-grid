"""Use 24 extra fourth-window factors to certify a simultaneous cancellation."""

from collections import Counter
from math import isqrt
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_bands import blocks, monomials, radix_rows
from proth_diffusion_bridge import certificates
from proth_diffusion_jointmask import formal
from proth_diffusion_limit4 import FIXED, system
from proth_diffusion_recode import (
    PRIMES, TARGET, certified, impose, parity, select, selectors,
)
from proth_diffusion_slope import direct
from proth_diffusion_windows import (
    codes, counts, expansion, final_rows, index, leftovers, spaces, transition,
)

EXTRA = (109, 113, 127, 151, 307, 491, 619, 641, 2909, 6299, 10601, 13523,
         45833, 65033, 65357, 92921, 124097, 224177, 915053, 2390803, 2893867,
         3224267, 5586131, 13921559)


def recover():
    """Solve with the original profile and low-weight constraints at cap 64."""
    assert tuple(PRIMES) == FIXED
    assert all(fmpz(p).is_prime() for p in FIXED+EXTRA)
    groups = selectors()
    bands, raw, equations, constant, words, fourth, unknown = system(64, groups)
    pending = Counter()
    for a, c in unknown:
        pending[c] |= 1 << (a//2)
    remaining = leftovers(pending, 4, EXTRA)
    assert (len(unknown), len(remaining)) == (155, 97)
    impose(equations, (fourth[key] for key in sorted(remaining)))
    impose(equations, [constant])
    selection = select(equations, raw[TARGET])
    active = {key for key, row in bands.items() if row & selection}
    heights = {a: tuple(h for (b, h), row in raw.items() if a == b and row & selection)
               for a in (1, 3, 5, 7)}
    odd = {label for label, row in fourth.items() if parity(row & selection)}
    assert (len(active), sum(map(len, heights.values()))) == (147, 53)
    assert len(odd) == 583 and len(odd & unknown) == 33
    assert not (odd & remaining)
    selected = [sum(1 << index(*s) for s in group) for group in groups]
    end = final_rows(active)
    matrices = [transition(i) for i in (0, 1)]
    for k in (1, 3):
        columns = codes(matrices, selected, end, k, 64)
        assert not columns[0]
        if k == 3:
            expected = [sum(parity(v & selection) << i for i, v in enumerate(row))
                        for row in words]
            assert columns == expected
        labels = expansion(columns)
        factors = FIXED if k == 1 else FIXED+EXTRA
        assert not leftovers(labels, (k+5)//2, factors)
        if k == 3:
            assert odd == {(2*i+1, c) for c, mask in labels.items() for i in monomials(mask)}
    return active, heights


def controls(active, heights):
    assert formal(active, heights) == [(57, 1, 16)]
    assert all(certified(a, h) for a, group in heights.items() for h in group
               if (a, h) != TARGET)
    for m in (11, 12):
        base = 1 << (m-4)
        limit = 64*base//3
        row = radix_rows(limit)
        matches = 0
        for x in range(1, limit+1):
            for cost in monomials(row(x)):
                if 4*cost-x > 64*base:
                    break
                matches += blocks(x, cost, base) in active
        row.cache_clear()
        scale = 2 if m % 2 else 1
        empty = sum(h == scale*isqrt(h//scale)**2 for group in heights.values() for h in group)
        raw = sum(len(direct(a*a+(h << m))) for a, group in heights.items() for h in group)
        assert (raw+empty+1+matches) % 2 == 0
        print("Exponent, band hits, empty terms, parity of raw sum", m, matches, empty, raw % 2)
        if m % 2:
            assert empty % 2
    groups = selectors()
    selected = [sum(1 << index(*s) for s in group) for group in groups]
    matrices = [transition(i) for i in (0, 1)]
    end = final_rows(active)
    for rows in (selected, [1 << i for i in range(len(end))]):
        counts(*spaces(rows, matrices), [end])
    fifth = expansion(codes(matrices, selected, end, 5, 64))
    assert len(leftovers(fifth, 5)) == 196
    assert len(leftovers(fifth, 5, FIXED+EXTRA)) == 166
    print("Selected heights", heights)
    print("Selected bands", sorted(active))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    certificates()
    controls(*recover())
    print("CPU seconds", round(process_time()-start, 4))
