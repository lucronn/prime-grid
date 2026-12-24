"""Maximize coverage of the cheapest classes with arbitrary within-class swaps."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import localcontext
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path

from flint import ctx
import numpy as np

from gfn_family_four_forced import JOBS, price_order, primary, prune, verify_multiplicities


def first_excess(first, side):
    """First label forcing more keys than available on either axis."""
    return min(int(np.partition(keys, side)[side]) for keys in first)


def fixed_prefix(table, first, side, stop):
    """Retain the fixed order until an axis overflows, checking attainability."""
    kept = []
    for axis, required in zip((1, 0), first, strict=True):
        available = np.flatnonzero(required >= stop)
        load = np.count_nonzero(table < stop, axis=axis)
        discard = available[np.argsort(load[available], kind="stable")[:len(required)-side]]
        kept.append(np.delete(np.arange(len(required)), discard))
    covered = np.zeros(table.size+1, dtype=bool)
    covered[table[np.ix_(*kept)]] = True
    assert covered[:stop].all() and not covered[stop]


def choose(weights, options, capacity):
    order = np.argsort(-weights[options], kind="stable")
    return options[order[:capacity]]


def assign(singles, edges, options, capacity):
    """Orient each two-key reward and take the largest credited weights per axis."""
    best = -1
    for assigned in product(*edges):
        weights = singles.copy()
        for key in assigned:
            weights[key] += 1
        selected = [choose(weights, group, cap) for group, cap in zip(options, capacity, strict=True)]
        score = int(weights[np.concatenate(selected)].sum())
        if score > best:
            best = score
            solution = selected
    return best, solution


def enumerate_endpoints(singles, edges, options, capacity):
    """Independently choose subsets of ambiguous keys and fill from singleton counts."""
    marked = sorted({key for pair in edges for key in pair})
    marked_set = set(marked)
    head = []
    for group in options:
        values = sorted((int(singles[i]) for i in group if i not in marked_set), reverse=True)
        head.append([0, *np.cumsum(values, dtype=np.int64)])
    left = set(options[0])
    best = 0
    for mask in range(1 << len(marked)):
        active = {key for j, key in enumerate(marked) if mask & (1 << j)}
        k = len(active & left)
        slots = (capacity[0]-k, capacity[1]-(len(active)-k))
        if any(n < 0 or n >= len(row) for n, row in zip(slots, head, strict=True)):
            continue
        value = sum(int(singles[key]) for key in active)
        value += sum(a in active or b in active for a, b in edges)
        value += sum(int(row[n]) for n, row in zip(slots, head, strict=True))
        best = max(best, value)
    return best


def optimize(x, y, ordered, table, first, ends, side):
    n = len(x)
    limit = first_excess(first, side)
    bucket = int(ends.searchsorted(limit, side="right"))
    start, stop = int(ends[bucket-1]), int(ends[bucket])
    assert bucket > 0 and start <= limit < stop

    row, col = (keys < start for keys in first)
    present = np.zeros(len(ordered)+1, dtype=bool)
    present[table[np.ix_(row, col)]] = True
    missing = np.flatnonzero(~present[:stop])
    assert missing.min() >= start and np.all(table[np.ix_(~row, ~col)] >= stop)

    # Table values are zero-based positions in the complete pricing order.
    # A missing product can use a single extra row or column at any address.
    mask = np.zeros(len(ordered)+1, dtype=bool)
    mask[missing] = True
    locations = {int(z): [] for z in missing}
    for i, j in zip(*np.nonzero(mask[table]), strict=True):
        assert row[i] != col[j]
        locations[int(table[i,j])].append(int(i if not row[i] else n+j))
    assert all(1 <= len(keys) <= 2 for keys in locations.values())
    singles = np.zeros(2*n, dtype=np.int32)
    edges = []
    for keys in locations.values():
        if len(keys) == 1:
            singles[keys[0]] += 1
        else:
            edges.append(tuple(keys))
    assert len(edges) <= 5
    options = (np.flatnonzero(~row), n+np.flatnonzero(~col))
    capacity = (side-int(row.sum()), side-int(col.sum()))
    score, (a, b) = assign(singles, edges, options, capacity)
    assert score == enumerate_endpoints(singles, edges, options, capacity)
    row[a] = True
    col[b-n] = True
    assert row.sum() == col.sum() == side

    # Independent sorted multiplication on the chosen axes. Every earlier
    # price bin must remain full and exactly the predicted deficit is allowed.
    optimum = stop-len(missing)+score
    covered = prune.enumerate_mask(x[row], y[col], ordered[:stop])
    assert covered[:start].all() and covered.sum() == optimum < stop
    fixed_prefix(table, first, side, limit)
    assert limit <= optimum
    print(side, bucket, len(edges), limit, optimum, optimum-limit, stop-optimum)
    return limit, optimum, stop


def retention(n):
    variance = Fraction("0.874092629")*n
    gap = JOBS-Fraction(n, 2)
    assert gap > 0
    print("Supply, needed retention, conditional chance upper bound",
          n, JOBS/n, float(variance/(variance+gap**2)))


def main(path):
    live = prune.load(path, "<u8", prune.REFERENCE[40][2])
    with redirect_stdout(None):
        x, y = (np.array(sorted(axis), dtype="<u8") for axis in prune.even.axes())
        classes, *_ = prune.even.census(live, depth=40)
        rows = primary.full_prices(classes, primary.reductions())
        order = price_order(live)
    assert sha256(order).hexdigest() == "ae1834d7bcc8e4101c18841e2f77bd9535d5763319545fd333534c5317bead8c"
    ends = np.cumsum([count for _, _, count in rows])
    assert len(ends) == 337 and ends[-1] == len(live)
    original = prune.addresses(x, y, live)
    unique = verify_multiplicities(x, y, live, original)
    ranks = np.empty(len(live)+1, dtype=np.int32)
    ranks[order] = np.arange(len(live))
    ranks[-1] = len(live)
    table = ranks[original]
    del original
    single = np.where(unique, table, len(live))
    first = (single.min(axis=1), single.min(axis=0))
    del unique, single, ranks
    ordered = live[order]
    print("Side, zero-based last class, duplicates, fixed, flexible, added, short of full class")
    cases = {side: optimize(x, y, ordered, table, first, ends, side)
             for side in (*range(2432, 2673, 16), 2674)}
    assert cases[2672][0] == 2_795_997
    assert cases[2432][1] < JOBS <= cases[2448][1] < prune.FLOOR
    assert all(cases[a][1] < cases[b][1] for a, b in zip(cases, list(cases)[1:]))
    for length in cases[2672]:
        retention(length)
    print("Retention even on side 2674", JOBS/cases[2674][1])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable coverage checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path)
    with ctx.workprec(224), localcontext(prec=80):
        main(parser.parse_args().live)
