"""Count indispensable two-axis lookups on the price-ordered public 42-bit grid."""
from collections import defaultdict
from decimal import Decimal, localcontext
from math import comb, isqrt

import numpy as np
from flint import ctx

from gfn_discovery_parity_grid import LOW, SIZE, VARIABLE, family_ranks, unpack
from gfn_discovery_prefix42 import SIZE42, inventory
from gfn_family_column_price import PLANS
from gfn_family_key_palette import components, permanent

PLAN = PLANS[Decimal(1)]


def by_bits(columns, rows, raw, owners):
    """Give every possible presentation the cell index of its first occurrence."""
    triples = np.array([sum(1 << i for i in group) for _, group in columns], dtype=np.uint64)
    pairs = np.array([sum(1 << i for i in r.pair) for r in rows], dtype=np.uint64)
    groups = defaultdict(list)
    for i, row in enumerate(rows):
        groups[row.d].append(i)
    lookup = np.full(raw.shape, -1, dtype=np.int32)
    for indices in groups.values():
        local, col = np.nonzero(raw[indices])
        row = np.asarray(indices)[local]
        assert not np.any(pairs[row] & triples[col])
        codes = pairs[row] | triples[col]
        _, first, inverse = np.unique(codes, return_index=True, return_inverse=True)
        assert np.array_equal(np.sort(first), np.flatnonzero(owners[row, col]))
        cells = row*SIZE+col
        lookup[row, col] = cells[first][inverse]
    return lookup


def check_by_ranks(columns, rows, raw, owners, lookup):
    """Independently match the first presentation with a five-set combinatorial rank."""
    last = np.zeros(comb(len(VARIABLE), 5), dtype=np.int16)
    first = np.empty(len(last), dtype=np.int32)
    count = np.zeros_like(last, dtype=np.uint8)
    private = np.zeros_like(raw)
    group = []

    def finish_group():
        for i, mask, ranks in group:
            private[i, mask] = count[ranks] == 1
        count.fill(0)
        group.clear()

    for i, mask, ranks in family_ranks(columns, rows, raw):
        if group and rows[group[0][0]].d != rows[i].d:
            finish_group()
        group.append((i, mask, ranks))
        count[ranks] += 1
        fresh = last[ranks] != rows[i].d
        assert np.array_equal(fresh, owners[i, mask])
        last[ranks] = rows[i].d
        first[ranks[fresh]] = i*SIZE + np.flatnonzero(mask)[fresh]
        assert np.array_equal(lookup[i, mask], first[ranks])
    finish_group()
    assert np.all(lookup[~raw] == -1)
    return private


def mandatory(live, order, ranks, giant, cutoff, single):
    counts = np.bincount(ranks[live], minlength=cutoff+1)
    assert len(counts) == cutoff+1 and counts[0] == 0 and counts[1:].min() >= 1
    print("Cut, raw edges, bases by multiplicity from 1", cutoff, int(live.sum()),
          np.bincount(counts[1:])[1:].tolist())
    private = np.zeros_like(live)
    private[live] = counts[ranks[live]] == 1
    assert np.array_equal(private, single & live)
    assert private.sum() == (counts == 1).sum()
    assert np.all(order[private] == ranks[private])
    cols, rows = private.sum(axis=0), private.sum(axis=1)
    essential = np.concatenate((cols, rows)) > 0
    print("Mandatory columns, rows, in giant, minimum private degrees",
          int((cols > 0).sum()), int((rows > 0).sum()), int(essential[giant].sum()),
          int(cols.min()), int(rows.min()))
    reduced = live & (cols > 0) & (rows[:, None] > 0)
    native = (order > 0) & (order <= cutoff)
    assert cols.min() > 0 and np.all(live[native])
    print("Optional zero-based rows", np.flatnonzero(rows == 0).tolist())
    print("Optional rows with owner, with presentation, owners to reassign",
          int(native[rows == 0].any(axis=1).sum()), int(live[rows == 0].any(axis=1).sum()),
          int(native[~reduced].sum()))
    chosen = np.full(cutoff+1, -1, dtype=np.int32)
    chosen[ranks[reduced]] = np.flatnonzero(reduced)
    chosen[order[native & reduced]] = np.flatnonzero(native & reduced)
    assert np.all(chosen[1:] >= 0) and np.all(reduced.flat[chosen[1:]])
    assert np.array_equal(ranks.flat[chosen[1:]], np.arange(1, cutoff+1))
    assert np.count_nonzero(order.flat[chosen[1:]] == 0) == native[~reduced].sum()


def gram(matrix):
    """Absolute row sum and Frobenius bounds for the signed Gram matrix."""
    words = [int.from_bytes(bits, "little")
             for bits in np.packbits(matrix, axis=1, bitorder="little")]
    sums = [SIZE]*SIZE
    trace = SIZE**3
    for i, left in enumerate(words):
        for j in range(i):
            entry = SIZE-2*(left ^ words[j]).bit_count()
            sums[i] += abs(entry)
            sums[j] += abs(entry)
            trace += 2*entry**2
    return max(sums), trace


def capacity(live, quota):
    row_bound, trace = gram(live)
    col_bound, other_trace = gram(live.T)
    assert trace == other_trace
    norm2 = min(row_bound, col_bound, isqrt(trace-1)+1)
    print("Gram max sums rows and columns, fourth moment, squared norm upper",
          row_bound, col_bound, trace, norm2)

    def upper(keys):
        area = keys*keys//4
        return min(area, (area+isqrt(norm2*area))//2)

    needed = next(k for k in range(2*SIZE+1) if upper(k) >= quota)
    print("Jobs, minimum keys, capacity below and at crossing, maximum fraction removed",
          quota, needed, upper(needed-1), upper(needed), 1-needed/(2*SIZE))
    for original, mask in [(487535, 219390), (420285, 203045)]:
        remaining = (2*SIZE*mask)//original
        print("Keys allowed by timing ratio and capacity", remaining, upper(remaining))
        assert remaining < needed


def main():
    if not __debug__:
        raise RuntimeError("Enable grid and lookup checks")
    with localcontext() as dec, ctx.workprec(224):
        dec.prec = 60
        columns, rows, cells, costs = inventory()
    assert np.all(costs[1:] >= costs[:-1])
    assert max(x for x, _ in columns) < 2**90 and max(r.key for r in rows) < 2**70
    assert LOW > 2**158
    assert (PLAN.rank, PLAN.jobs) == (3_418_894, 1_582_313)
    raw = unpack(r.raw for r in rows)
    owners = unpack(r.unique for r in rows)
    order = np.zeros_like(raw, dtype=np.int32)
    order.flat[cells] = np.arange(1, SIZE42+1)
    assert np.count_nonzero(order[owners]) == SIZE42
    lookup = by_bits(columns, rows, raw, owners)
    single = check_by_ranks(columns, rows, raw, owners, lookup)
    ranks = np.zeros_like(order)
    ranks[raw] = order.flat[lookup[raw]]
    assert np.array_equal(ranks[owners], order[owners])
    _, edges, _ = permanent(columns, rows)
    giant = max(components(edges), key=len)
    assert len(giant) == 3520
    for cutoff in (PLAN.rank, SIZE42):
        live = (ranks > 0) & (ranks <= cutoff)
        mandatory(live, order, ranks, giant, cutoff, single)
    capacity(ranks > 0, PLAN.jobs)


if __name__ == "__main__":
    main()
