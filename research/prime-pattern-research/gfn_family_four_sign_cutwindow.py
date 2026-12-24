"""Measure transfer of the low-cost 36-bit cut to two published sieve windows."""

from fractions import Fraction
from hashlib import sha256
from math import ceil
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

import gfn_family_four_sign_closure as closure
import gfn_family_four_sign_generators as gen
import gfn_family_four_sign_recount as census


DEMAND = 1_561_312
RETENTION = Fraction(288, 683)
TARGET = ceil((DEMAND+2)/RETENTION)
PUBLISHED = {
    36: (1_368_070, 1_829_363, 1_829_485),
    37: (1_333_251, 1_782_992, 1_782_662),
    38: (1_298_928, 1_737_056, 1_736_728),
}
ENDPOINT = "6c04037d3ff2cb8a592e7fcb1014b669e76764b2b74a5353064463b200709170"


def selected_edges(a, b, index, scalar, live, panel):
    """Reconstruct the induced subgraph from its physical endpoints."""
    _, raw, scales, tags, _, _, rows, columns, masks = panel
    by_pair = {(int(x), int(y)): i for i, (x, y) in enumerate(zip(a, b, strict=True))}
    assert len(by_pair) == len(a) and len(set(raw)) == len(raw)
    row_ids = np.array([by_pair[pair] for pair in raw], dtype=np.int32)
    assert sorted(set(tags)) == tags and sorted({tag//2 for tag in tags}) == scales
    # Odd tags denote an even primitive first coordinate, with sqrt(2) stripped.
    strip = (a % 2 == 0).astype(np.uint32)
    key = (scalar << 1) | strip[index]
    inside = np.isin(index, row_ids) & np.isin(key, tags)
    assert int(inside.sum()) == len(rows) == len(columns) == len(masks)
    assert (rows >= 0).all() and (columns >= 0).all()
    assert np.array_equal(row_ids[rows], index[inside])
    assert np.array_equal(np.asarray(tags)[columns], key[inside])
    assert np.array_equal(live[0, inside], (masks & 1) != 0)
    assert np.array_equal(live[1, inside], (masks & 2) != 0)
    return inside


def counts(bits, weight, inside, live):
    """Count both signs separately, preserving all selected entrants at each depth."""
    signs = live.sum(axis=0, dtype=np.uint8)
    total = tuple(int(signs[weight == k].sum()) for k in range(3))
    chosen = tuple(int(signs[inside & (weight == k)].sum()) for k in range(3))
    assert total == PUBLISHED[bits] and sum(total) == int(live.sum())
    assert sum(chosen) == int(live[:, inside].sum())
    projected = tuple(n*8*bits//683 for n in chosen)
    print("Depth, all, selected, projected by weight, projected total, margin",
          bits, total, chosen, projected, sum(projected), sum(projected)-DEMAND)
    if bits == 36:
        assert sum(chosen) >= TARGET and sum(projected) >= DEMAND
    return total, chosen


def compare(start, stop, stock):
    entrants, chosen = stock[start]
    passed, kept = stock[stop]
    for n, h, s, t in zip(entrants, passed, chosen, kept, strict=True):
        assert 0 < t <= s <= n and t <= h <= n and s-t <= n-h
    rate = Fraction(sum(kept), sum(chosen))
    whole = Fraction(sum(passed), sum(entrants))
    matched = sum(Fraction(s*h, n) for n, s, h in zip(entrants, chosen, passed, strict=True))
    matched /= sum(chosen)
    ratios = rate/whole, rate/matched
    print("Window, selected entrants and passes, rates selected/all/matched, relative lifts %",
          start, stop, sum(chosen), sum(kept),
          *(f"{float(r):.10f}" for r in (rate, whole, matched)),
          *(f"{float(100*(r-1)):+.8f}" for r in ratios))
    return min(ratios)


def main():
    data = gen.inventory(None, upper=36)
    a, b, index, scalar, weight, _, _, _, live = data
    with TemporaryDirectory() as work:
        folder = Path(work)
        closure.build(folder)
        panel = closure.optimize(data, folder, goals=(TARGET,), retention=RETENTION)
    inside = selected_edges(a, b, index, scalar, live, panel)
    del data, panel
    inside.setflags(write=False)
    print("Target, selected raw geometries, SHA-256 of raw boolean mask",
          TARGET, int(inside.sum()), sha256(inside.tobytes()).hexdigest(), flush=True)
    stock = {36: counts(36, weight, inside, live)}
    for bits in (37, 38):
        live = live & census.screen(a, b, index, scalar, bits-1, bits)
        stock[bits] = counts(bits, weight, inside, live)
    digest = sha256(live.tobytes()).hexdigest()
    assert digest == ENDPOINT
    print("38-bit SHA-256", digest)
    worst = min(compare(36, 37, stock), compare(37, 38, stock))
    compare(36, 38, stock)
    print("Both windows and controls, retention guard, enrichment lead",
          worst >= Fraction(99, 100), worst >= Fraction(101, 100))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks on the selected panel and the two windows")
    main()
