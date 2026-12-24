"""Cap the remaining local cost opportunity using only the released 42-bit grid."""

from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction as F

import numpy as np

from gfn_discovery_field_forecast import SCREEN42, advance, digest, field_counts
from gfn_discovery_five_exchange_price import controls
from gfn_discovery_parity_grid import VARIABLE, axis, screen, select, unpack
from gfn_discovery_parity_inventory import inventory
from gfn_discovery_parity_siblings import REVERSE_MASK
from gfn_family_packed_quartic import L, SPLIT
from gfn_family_packed_quartic_check import capacity, certificate, sizes


def counts(columns, rows, live):
    """Count by bit sets, and independently by the two prime marginals."""
    eligible = {i for i, q in enumerate(VARIABLE) if q in SPLIT and capacity(q) == 5}
    masks = [0]*4
    for j, (_, triple) in enumerate(columns):
        masks[len(eligible.intersection(triple))] |= 1 << j
    cells = Counter()
    bits = np.packbits(live, axis=1, bitorder="little")
    for row, packed in zip(rows, bits, strict=True):
        active = int.from_bytes(packed, "little")
        hits = len(eligible.intersection(row.pair))
        for k, mask in enumerate(masks):
            cells[hits+k] += (active & mask).bit_count()
    by_field = field_counts(columns, rows, live)
    occurrences = {VARIABLE[i]: int(by_field[i]) for i in sorted(eligible)}
    total = sum(occurrences.values())
    assert total == sum(k*v for k, v in cells.items())
    assert sum(cells.values()) == live.sum() and max(+cells) == 2
    print("Cells by multiplicity, fields, total uses", +cells, occurrences, total)
    return total


def released():
    with redirect_stdout(None):
        columns = axis()
        rows = select(columns)
        start = screen(columns, rows)
        live = unpack(inventory(columns, rows, start))
        live, _ = advance(columns, rows, live, 40)
        assert digest(live) == REVERSE_MASK
        live, _ = advance(columns, rows, live, 41)
        assert digest(live) == SCREEN42 and live.sum() == 3_603_715
    assert counts(columns, rows, unpack([r.unique for r in rows])) == 432_304
    return counts(columns, rows, live)


def opportunity(uses):
    with redirect_stdout(None):
        guard = certificate(5, *sizes(), mixed=True)
    room = F(151, 16) + F(1, L)
    jobs = 1_582_313
    lo, hi = 332_192_429, 332_824_911
    assert uses <= jobs and guard < room
    for w in (1, 2):
        transform, direct, short = controls(F(w))
        old = transform + min(direct, short)
        # Assign every occurrence to a full-length primary at the largest size.
        # Charge even the smallest primary at the lower endpoint in the denominator.
        for extra in (0, F(1, 2)):
            advantage = room + extra - guard
            fraction = advantage * uses * hi / (old * jobs * lo)
            print("Wide, extra reference charge, max primary percentage",
                  w, float(extra), float(100*fraction))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable grid and price checks")
    opportunity(released())
