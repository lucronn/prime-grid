"""Check balanced multiplier swaps against the public 32 through 42 bit screens."""

from math import gcd
from time import process_time

from flint import ctx
import numpy as np

from gfn_discovery_field_forecast import SCREEN42, advance, digest
from gfn_discovery_field_reverse import rebuild
from gfn_discovery_parity_grid import N, SIZE, axis, family_ranks, select, unpack, screen
from prime_thirteen_balanced import assignments, fingerprint, line_mask, orient, uncertainty, yields


def rectangles(columns, rows, live):
    eligible = live.copy()
    for i, row in enumerate(rows):
        if gcd(row.d//2, 30_030) != 1:
            eligible[i] = False
    # family_ranks visits d in ascending order. For each S, keep the
    # first two surviving multipliers, independent of their later scores.
    rank_parts, indices = [], []
    for i, mask, ranks in family_ranks(columns, rows, eligible):
        rank_parts.append(ranks)
        indices.append(i*SIZE+np.flatnonzero(mask))
    ranks = np.concatenate(rank_parts)
    cells = np.concatenate(indices)
    order = np.argsort(ranks, kind="stable")
    keys, starts, counts = np.unique(ranks[order], return_index=True, return_counts=True)
    first = starts[counts >= 2]
    pairs = cells[order[first[:, None]+np.arange(2)]]
    d = np.asarray([row.d for row in rows])[pairs//SIZE]
    assert np.all(d[:, 0] < d[:, 1])
    group = d[:, 0]*1000+d[:, 1]
    by_group = np.argsort(group, kind="stable")
    groups, sizes = np.unique(group[by_group], return_counts=True)
    within = np.arange(len(pairs))-np.repeat(sizes.cumsum()-sizes, sizes)
    keep = (within % 2 == 0) & (within+1 < np.repeat(sizes, sizes))
    top = np.flatnonzero(keep)
    rng = np.random.default_rng(202612235000)
    selected = top[np.sort(rng.permutation(len(top))[:8192])]
    sample = by_group[(selected[:, None]+np.arange(2)).ravel()]
    assert np.all(d[sample[::2]] == d[sample[1::2]])
    assert np.all(keys[counts >= 2][sample[::2]] < keys[counts >= 2][sample[1::2]])
    print("Eligible cells, distinct S, usable S, d pairs, rectangles, sample",
          len(cells), len(keys), len(first), len(groups), len(top), len(selected))
    return pairs[sample]


def centers(columns, rows, pairs):
    cores = set()
    centers = []
    for first, second in pairs:
        left, right = divmod(int(first), SIZE)
        row = rows[left]
        s = row.key*columns[right][0]//row.d
        u, v = divmod(int(second), SIZE)
        assert rows[u].key*columns[v][0] == s*rows[u].d
        assert s not in cores and row.d < rows[u].d
        cores.add(s)
        centers.extend([s*(row.d//2), s*(rows[u].d//2)])
    assert len(set(centers)) == len(centers)
    return centers


def main():
    ctx.threads = 1
    columns = axis()
    rows = select(columns)
    initial = unpack(screen(columns, rows))
    pairs = rectangles(columns, rows, initial)
    fingerprint("Grid cells", pairs.astype("<u4"))
    assert initial.flat[pairs].all()
    points = centers(columns, rows, pairs)
    begin = process_time()
    masks = np.fromiter(map(line_mask, points), dtype="<u2", count=len(points)).reshape(pairs.shape)
    random = np.random.default_rng(202612233000+N).integers(
        0, 2, size=len(pairs)//2, dtype=np.uint8)
    dense = orient(np.bitwise_count(masks), random)
    print("Line CPU seconds, counts", process_time()-begin, np.bincount(np.bitwise_count(masks.ravel())))
    fingerprint("Oriented masks", masks)
    fingerprint("Density choices", dense)

    cuts = rebuild(columns, rows)
    assert np.array_equal(initial, cuts[32])
    cuts[42], _ = advance(columns, rows, cuts[41], 41)
    assert digest(cuts[42]) == SCREEN42 and cuts[42].sum() == 3_603_715
    direct = orient(cuts[40].flat[pairs].astype(np.uint8), random)
    passed = cuts[42].flat[pairs].astype(np.uint8)
    fingerprint("42-bit flags", passed)
    print("All sampled passes at 32, 40, 41, 42", [cuts[b].flat[pairs].sum() for b in (32,40,41,42)])
    for name, choices in (("random", random), ("dense", dense), ("direct", direct)):
        mask = assignments(choices)
        assert np.all(mask.sum(axis=1) == 1)
        print(name, "slots, passed 40, passed 42", mask.sum(),
              cuts[40].flat[pairs][mask].sum(), passed[mask].sum())
    uncertainty(yields(passed), dense, N)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable public mask checks")
    main()
