"""Test completion of product-grid squares within and across two public screens."""

from argparse import ArgumentParser
from hashlib import sha256
from itertools import product
from math import gcd
from pathlib import Path
from random import Random
from time import process_time

import numpy as np

from gfn_family_four_lines import REFERENCE, assess, census, grid, training


SEED = 20261223406


def small_fields():
    """Exhaust all triples of roots for miniature fourth-power examples."""
    checks = 0
    for p in (5, 17, 41, 73, 97, 113, 193, 257):
        for b in range(5):
            roots = {x for x in range(1, p) if pow(4*x**4, 2**b, p) == p-1}
            for u, v, w in product(roots, repeat=3):
                assert u*v*pow(w, -1, p) % p in roots
                checks += 1
    assert checks > 0
    print("Small-field triples", checks)


def counts(board, positions):
    """Histogram by number of successful neighbors, leaving out incomplete squares."""
    side = len(board)
    padded = np.pad(board, 6)
    hist = np.zeros((4, side, side), dtype=np.uint8)
    for step in range(1, 7):
        for di, dj in product((-step, step), repeat=2):
            def shifted(i, j):
                return padded[6+i:6+i+side, 6+j:6+j+side]

            a = shifted(di, 0)
            b = shifted(0, dj)
            c = shifted(di, dj)
            valid = (a > 0) & (b > 0) & (c > 0)
            total = a+b+c
            for n in range(4):
                hist[n] += valid & (total == 3+n)
    result = hist.reshape(4, -1)[:, positions]
    assert result.sum(axis=0).max() <= 24
    return result


def check_sample(board, positions, hist):
    side = len(board)
    rng = Random(SEED)
    indices = [int(positions.argmin()), int(positions.argmax())]
    indices.extend(rng.sample(range(len(positions)), min(1000, len(positions))))
    for index in indices:
        i, j = divmod(int(positions[index]), side)
        expected = [0]*4
        for x in range(max(0, i-6), min(i+7, side)):
            if i == x:
                continue
            for y in (j-abs(i-x), j+abs(i-x)):
                if 0 <= y < side:
                    other = (board[i, y], board[x, j], board[x, y])
                    if all(other):
                        expected[other.count(2)] += 1
        assert hist[:, index].tolist() == expected


def rankings(board, positions, live):
    hist = counts(board, positions)
    check_sample(board, positions, hist)
    prob = len(live)/np.count_nonzero(board)
    total = hist.sum(axis=0)
    score = np.zeros(len(live))
    for n, row in enumerate(hist):
        score += row*((-prob)**(3-n)*(1-prob)**n)
    score /= np.sqrt(np.maximum(total, 1))
    assert np.isfinite(score).all()
    print("Counts in 0 to 3, empty, total", hist.sum(axis=1), (total == 0).sum(), total.sum())
    low = (live & 127).astype(np.int32)
    labels, group = np.unique((live >> 30)*128+(low & -low), return_inverse=True)
    group = group.astype(np.int32)
    members = np.argsort(group, kind="stable").astype(np.int32)
    rng = np.random.default_rng(SEED)
    random = np.zeros(len(live), dtype=bool)
    high = np.zeros_like(random)
    for part in np.split(members, np.cumsum(np.bincount(group))[:-1]):
        rng.shuffle(part)
        quota = len(part)//2
        random[part[:quota]] = True
        order = np.argsort(-score[part], kind="stable")
        high[part[order[:quota]]] = True
    predictions = {"random": np.packbits(random), "three corners": np.packbits(high)}
    print("Frozen predictions", sha256(b"".join(predictions.values())).hexdigest(), flush=True)
    return labels//128, group, predictions


def spanning_tree(hits):
    """Restrict every component to the star of its first row and first column."""
    t, i, j = hits.T

    def first(axis):
        keys = (t << 12) | axis
        _, index, inverse, degree = np.unique(keys, return_index=True, return_inverse=True,
                                              return_counts=True)
        return index[inverse], degree[inverse]

    row, cols = first(i)
    column, rows = first(j)
    edges = np.arange(len(hits))
    keep = (row == edges) | (column == edges)
    root = column[row]
    assert np.array_equal(root, row[column])
    assert np.all(keep[row] & keep[column] & keep[root])
    # Verify exact completeness, including every grid address omitted from the two stars.
    components, size = np.unique(root, return_counts=True)
    assert np.array_equal(size, rows[components]*cols[components])
    assert np.array_equal(i[root], i[column]) and np.array_equal(j[root], j[row])
    assert np.array_equal(t, t[root])
    assert keep.sum() == (rows[components]+cols[components]-1).sum()
    rectangles = (rows[components]-1)*(cols[components]-1)
    assert rectangles.sum() == (~keep).sum()
    print("Components, cyclic, largest area, hits, implied, implied %",
          len(size), (rectangles > 0).sum(), size.max(), len(hits), (~keep).sum(),
          round(100*(~keep).mean(), 6))
    return keep


def row_bound(x, y):
    """Bound a second hit in the same row, conditional on one live hit."""
    lo, hi = int(x.min())*int(y.min()), int(x.max())*int(y.max())
    assert hi < min(2*lo, 5**17, (lo//64)**2)
    for axis in (x, y):
        assert (axis % 3).all() and (axis % 16).all()

    # Independent two-dimensional count of all compatible right hand sides.
    checks = 0
    for t in range(2, 13):
        for a, b in product(range(4), repeat=2):
            if gcd(a, b) != 1:
                continue
            for c, d in product(range(4), repeat=2):
                determinant = a*d-b*c
                if determinant == 0:
                    continue
                histogram = np.zeros((t, t), dtype=int)
                for u, v in product(range(t), repeat=2):
                    histogram[(a*u+b*v) % t, (c*u+d*v) % t] += 1
                assert np.all(histogram.sum(axis=1) == t)
                assert set(np.unique(histogram)) <= {0, gcd(t, determinant)}
                checks += t*t
    print("Small affine checks", checks)
    for bits in (54, 64, 74, 84):
        limit = (len(y)-1)*256/(1 << (bits-24))
        print("At least bits, conditional implied edge fraction ceiling", bits, limit)


def same_prime():
    x, y = (np.array(list(axis), dtype="<u8") for axis in grid.axes())
    row_bound(x, y)
    live = grid.screen()
    ts = [t for t in census.progression() if t >= 256]
    hits = census.direct(x, y, ts)
    lo = 0
    for depth in (36, 40):
        end = int(hits[:, 0].searchsorted(1 << (depth-24)))
        assert sha256(hits[:end]).hexdigest() == REFERENCE[depth][1]
        band = hits[lo:end]
        keep = spanning_tree(band)
        full = np.zeros(len(live), dtype=bool)
        limited = np.zeros_like(full)
        full[census.positions(band, x, y, live)] = True
        limited[census.positions(band[keep], x, y, live)] = True
        assert np.all(full | ~limited)
        print("Depth, full removals, lost without completion", depth, full.sum(),
              (full & ~limited).sum())
        live = live[~full]
        assert sha256(live).hexdigest() == REFERENCE[depth][2]
        lo = end


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path, help="Public 40-bit inventory")
    args = parser.parse_args()
    small_fields()
    board, positions, live = training()
    start = process_time()
    forecasts = rankings(board, positions, live)
    print("Ranking CPU", process_time()-start)
    del board, positions
    assess(args.live, live, *forecasts, {})
    del live, forecasts
    same_prime()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable replay checks")
    main()
