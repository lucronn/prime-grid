"""Cancel three windows with a simultaneous low-weight cutoff at R/2."""

from math import isqrt
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_bands import blocks, monomials, radix_rows
from proth_diffusion_bridge import certificates
from proth_diffusion_jointmask import formal
from proth_diffusion_limit4 import FIXED, base_system, window_forms
from proth_diffusion_recode import (
    TARGET, certified, impose, parity, prefixes, reduce_row, select, selectors, short_labels,
)
from proth_diffusion_slope import direct
from proth_diffusion_squares import fold, unresolved
from proth_diffusion_wide import EXTRA

FIFTH = (
    139, 149, 157, 163, 181, 199, 211, 241, 271, 277, 293, 337, 401, 443, 457, 521, 557,
    601, 691, 797, 1187, 1327, 1409, 1511, 1553, 1583, 1733, 1789, 1823, 1889, 1997,
    2243, 2579, 2659, 2833, 3209, 3833, 6637, 7393, 7529, 7643, 8237, 9011, 10831, 11587,
    17489, 25471, 25999, 33091, 35897, 44917, 47149, 59077, 73999, 75883, 132667, 134417,
    168029, 181501, 183319, 211663, 225289, 352301, 1246711, 1896781, 2055253, 2586799,
    3929063, 7496347, 23173153, 99797849,
)

FACTORS = FIXED + EXTRA + FIFTH


def recover():
    """Reconstruct the simultaneous solution from the 71 additional prime witnesses."""
    assert all(certified(a, 1) for a in (1, 3, 5))
    assert len(set(FACTORS)) == 172 and all(fmpz(p).is_prime() for p in FACTORS)
    groups = selectors()
    assert len(prefixes(4)) == 9
    bands, raw, eq, constant, third = base_system(64, groups, width=4)
    windows = {}
    for j, remaining in ((3, 10), (4, 52), (5, 358)):
        steps = 2*j-5
        words = third if j == 3 else window_forms(64, bands, groups, steps)
        impose(eq, words[0])
        labels = short_labels(32 << steps, words)
        unknown = unresolved(labels, j, FACTORS)
        assert len(unknown) == remaining
        impose(eq, (unknown[key] for key in sorted(unknown)))
        windows[j] = labels

    target = raw[TARGET]
    assert len(eq) == 815 and not reduce_row(eq, constant)
    mask = select(eq, target)
    active = {key for key, row in bands.items() if mask & row}
    heights = {a: tuple(h for (b, h), row in raw.items() if a == b and mask & row)
               for a in (1, 3, 5, 7)}
    assert (len(active), sum(map(len, heights.values()))) == (164, 52)
    assert all(certified(a, h) for a, group in heights.items() for h in group
               if (a, h) != TARGET)
    assert formal(active, heights) == [(2, 1, 0), (3, 0, 1), (4, 1, 1),
                                       (15, 1, 4), (29, 1, 8)]
    for j, expected in ((3, (99, 18)), (4, (495, 90)), (5, (1955, 393))):
        odd = {key: 1 for key, row in windows[j].items() if parity(mask & row)}
        counts = len(odd), len(fold(odd, j))
        assert counts == expected and not unresolved(odd, j, FACTORS)
        print("Split, odd, normalized", j, *counts)
    return active, heights


def direct_controls(active, heights):
    """Two small exponents with their own raw values and boundary terms."""
    for m in (11, 12):
        base = 1 << (m-4)
        limit = 64*base//3
        row = radix_rows(limit)
        total = 0
        for x in range(1, limit+1):
            for cost in monomials(row(x)):
                if 4*cost-x > 64*base:
                    break
                total += blocks(x, cost, base) in active
        row.cache_clear()

        def raw(a, h):
            return len(direct(a*a+(h << m))) % 2

        count = sum(raw(a, h) for a, group in heights.items() for h in group)
        scale = 2 if m % 2 else 1
        empty = sum(h == scale*isqrt(h//scale)**2 for group in heights.values() for h in group)
        # Five known profiles. J3(1) occurs twice in the corrections.
        correction = 1 ^ raw(1, 1) ^ raw(5, 1)
        print("Exponent, band hits, raw ones, empty, correction", m, total, count,
              empty, correction)
        assert (count+empty+correction+total) % 2 == 0


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    certificates()
    active, heights = recover()
    direct_controls(active, heights)
    print("Selected raw heights", heights)
    print("Selected bands", sorted(active))
    print("CPU seconds", round(process_time()-start, 4))
