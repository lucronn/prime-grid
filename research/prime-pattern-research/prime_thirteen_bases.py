"""Trace every selected 13-base progression through published sieve masks."""

from collections import defaultdict
from contextlib import redirect_stdout
from math import sqrt

import numpy as np

import gfn_discovery_parity_grid as grid
from gfn_discovery_field_forecast import SCREEN42, advance, digest
from gfn_discovery_field_reverse import rebuild
from gfn_discovery_height_blocks import SETUP_MS
from gfn_discovery_parity_check import Plan
from gfn_discovery_parity_kernel import parameters
from gfn_discovery_parity_schedule import witness


def line_cells(columns, rows):
    # Map each (multiplier, five-field rank) to its one canonical cell.
    by_d = defaultdict(list)
    for i, mask, ranks in grid.family_ranks(columns, rows, grid.unpack(r.unique for r in rows)):
        cells = i*grid.SIZE+np.flatnonzero(mask)
        by_d[rows[i].d].append(np.column_stack((ranks, cells)).astype(np.int32))
    ordered = {}
    for d, pieces in by_d.items():
        entries = np.concatenate(pieces)
        entries = entries[np.argsort(entries[:, 0])]
        assert np.all(np.diff(entries[:, 0]) > 0)
        ordered[d] = entries
        pieces.clear()

    # Intersect end points first. The proof for the unscreened grid requires
    # exactly these 18 possible starts and multiplier step six.
    result = []
    for d in range(458, 509, 2):
        if d % 3 == 0:
            continue
        keys = ordered[d][:, 0]
        for j in range(12, 0, -1):
            keys = np.intersect1d(keys, ordered[d+6*j][:, 0], assume_unique=True)
        members = []
        for j in range(13):
            entries = ordered[d+6*j]
            members.append(entries[np.searchsorted(entries[:, 0], keys), 1])
        result.append(np.column_stack([keys, *members]))
    lines = np.concatenate(result)
    assert len(lines) == 57_288 and len(np.unique(lines[:, 1:])) == 451_380
    return lines


def surviving(lines, live):
    complete = lines[np.all(live.ravel()[lines[:, 1:]], axis=1)]
    cells = np.unique(complete[:, 1:])
    products = np.unique(complete[:, 0])
    # Each window has exactly one first cell. Maximal runs begin at
    # a first cell that is absent from the list of second cells.
    runs = len(np.setdiff1d(complete[:, 1], complete[:, 2], assume_unique=True))
    assert len(cells) == len(complete)+12*runs
    return complete, cells, len(products), runs


def matched(rows, cells, before, after):
    # Retrospective within-d comparison, including all same-d controls.
    chosen = np.zeros_like(before)
    chosen.flat[cells] = True
    assert not (chosen & ~before).any() and not (after & ~before).any()
    d = np.array([r.d for r in rows])
    removed = before & ~after
    expected = variance = 0.0
    for value in np.unique(d):
        ix = d == value
        population = int(before[ix].sum())
        count = int(chosen[ix].sum())
        rate = int(removed[ix].sum())/population
        expected += rate*count
        variance += rate*(1-rate)*count*(population-count)/(population-1)
    lost = int((chosen & removed).sum())
    print("Losses, matched mean, reference SD, standardized difference", lost, expected,
          sqrt(variance), (lost-expected)/sqrt(variance))


def reuse(columns, rows, line):
    from collections import Counter
    plans = []
    for cell in line[1:]:
        i, j = divmod(int(cell), grid.SIZE)
        factors = sorted(rows[i].pair+columns[j][1])
        variables = [grid.VARIABLE[t] for t in factors]
        plans.append(Plan(variables, list(grid.PRIMES[:6]), rows[i].d, Counter()))
    first = plans[0]
    for k, p in enumerate(plans):
        assert p.s == first.s and p.d == first.d+6*k
        assert p.fields == first.fields and p.matrix == first.matrix
        assert witness(p) == witness(first)
    for mul in (1, 3):
        assert len({parameters(p, mul) for p in plans}) == 13
    print("Shared field plan, matrix and witness. Distinct carry plans for both multipliers.")


def main():
    with redirect_stdout(None):
        columns = grid.axis()
        rows = grid.select(columns)
        masks = rebuild(columns, rows)
        masks[42], _ = advance(columns, rows, masks[41], 41)
    assert digest(masks[42]) == SCREEN42 and masks[42].sum() == 3_603_715
    lines = line_cells(columns, rows)
    print("Cut, active, windows, distinct cells, products, maximal runs")
    for cut, live in masks.items():
        complete, cells, products, runs = surviving(lines, live)
        print(cut, live.sum(), len(complete), len(cells), products, runs)
        if cut == 41:
            matched(rows, cells, live, masks[42])
        if cut == 42 and len(cells):
            reuse(columns, rows, complete[0])
            saved = len(cells)-products
            print("Reusable primary setups, root seconds, broad preparation hours",
                  saved, SETUP_MS*saved/1000, saved)
            print("Every priming root on a disjoint 13-job block, seconds",
                  12*runs*SETUP_MS/1000)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all checks")
    main()
