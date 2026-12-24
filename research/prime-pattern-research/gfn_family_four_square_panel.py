"""Falsify the off-line 1% rule on disjoint fourth-power grid products."""

from argparse import ArgumentParser
from hashlib import sha256

import numpy as np

from gfn_family_four_lines import census, coordinates, grid
from gfn_family_four_square_lines import compare, interior_lines, square_counts, strata


SEED = 20261223798


def axes_for(number):
    """Return one consecutive block by rank, sorted by value on each axis."""
    axes = []
    for limits in grid.twist.AXES:
        ranked = grid.twist.axis(*limits, size=number*grid.SIZE, max_twos=grid.CAP)
        previous = set()
        if number > 1:
            previous = set(grid.twist.axis(*limits, size=(number-1)*grid.SIZE,
                                           max_twos=grid.CAP))
        fresh = sorted(ranked.keys()-previous)
        assert len(fresh) == grid.SIZE and not set(fresh).intersection(previous)
        axes.append(np.array(fresh, dtype="<u8"))
    return axes


def fresh_grid(number):
    original = grid.axes()
    assert all(list(axis) == list(table) for axis, table in
               zip(axes_for(1), original, strict=True))
    x, y = axes_for(number)
    products = grid.twist.candidates(x, y, max_twos=2*grid.CAP)
    disjoint = products
    for earlier in range(1, number):
        old = np.unique(np.multiply.outer(*axes_for(earlier)))
        disjoint = np.setdiff1d(disjoint, old, assume_unique=True)
        for batch in np.array_split(disjoint, 64):
            index = old.searchsorted(batch).clip(max=len(old)-1)
            assert not np.any(old[index] == batch)
        del old
    print("Original overlaps, remaining, digit endpoints", len(products)-len(disjoint),
          len(disjoint), *(grid.twist.digits(int(z)) for z in disjoint[[0, -1]]))
    return x, y, disjoint


def cut(x, y, products, indices):
    hits = census.direct(x, y, indices)
    keep = np.ones(len(products), dtype=bool)
    keep[census.positions(hits, x, y, products)] = False
    print("Retained, removed, digest", keep.sum(), (~keep).sum(),
          sha256(products[keep]).hexdigest())
    return keep


def local_scores(board, row, col, probability):
    """Evaluate the off-line mask by slicing each window without a prefix table."""
    windows = np.lib.stride_tricks.sliding_window_view(board, (13, 13))
    i, j = np.indices((13, 13))-6
    outside = (i*j != 0) & (i != j) & (i != -j)
    assert outside.sum() == 120
    result = np.empty(len(row), dtype=np.int32)
    for start in range(0, len(row), 4096):
        batch = slice(start, start+4096)
        tiles = windows[row[batch]-6, col[batch]-6]
        lines = (tiles[:, 6, :], tiles[:, :, 6], tiles.diagonal(axis1=1, axis2=2),
                 tiles[:, :, ::-1].diagonal(axis1=1, axis2=2))
        assert np.logical_or.reduce([(line == 2).all(axis=1) for line in lines]).all()
        neighbors = tiles[:, outside]
        n = np.count_nonzero(neighbors, axis=1)
        a = (neighbors == 2).sum(axis=1)
        result[batch] = np.rint((a-probability*n)/np.sqrt(n.clip(min=1))*1e6)
    return result


def freeze(board, positions, live, seed):
    centers, row, col = interior_lines(board, positions, archived=False)
    _, n = square_counts(board > 0, row, col)
    _, a = square_counts(board == 2, row, col)
    probability = len(live)/np.count_nonzero(board)
    score = np.rint((a-probability*n)/np.sqrt(np.maximum(1, n))*1e6).astype(np.int32)
    direct = local_scores(board, row, col, probability)
    assert np.array_equal(score, direct)
    labels, group = np.unique(strata(live[centers]), return_inverse=True)
    size = np.bincount(group)
    rng = np.random.default_rng(seed)
    random = np.zeros(len(centers), dtype=bool)
    selected = np.zeros_like(random)
    order = np.argsort(group, kind="stable")
    for part in np.split(order, np.cumsum(size)[:-1]):
        rng.shuffle(part)
        quota = len(part)//100
        random[part[:quota]] = True
        ranked = part[np.argsort(-score[part], kind="stable")]
        selected[ranked[:quota]] = True

    # Independently order all local scores at once, keeping the original tie order.
    ranked = order[np.lexsort((-direct[order], group[order]))]
    offsets = np.cumsum(size)-size
    rank = np.arange(len(ranked))-offsets[group[ranked]]
    assert np.array_equal(selected[ranked], rank < size[group[ranked]]//100)
    for mask in (random, selected):
        assert np.array_equal(np.bincount(group[mask], minlength=len(size)), size//100)
    digest = sha256(live[centers].astype("<u8"))
    digest.update(np.packbits(random))
    digest.update(np.packbits(selected))
    print("Interior, strata, zero quotas, frozen masks", len(centers), len(size),
          (size < 100).sum(), digest.hexdigest(), flush=True)
    return centers, labels, group, {"random1": random, "off1": selected}


def screen_panel(number):
    x, y, products = fresh_grid(number)
    indices = census.progression()
    initial = products[cut(x, y, products, [t for t in indices if t < 256])]
    del products
    keep = cut(x, y, initial, [t for t in indices if 256 <= t < 4096])
    first = coordinates(x, y, initial)
    board = np.zeros((len(x), len(y)), dtype=np.uint8)
    board.flat[first] = 1+keep.astype(np.uint8)
    assert np.count_nonzero(board) == len(initial)
    live = initial[keep]
    centers, labels, group, predictions = freeze(board, first[keep], live, SEED+number-2)
    del initial, board, first, keep
    passed = cut(x, y, live, [t for t in indices if t >= 4096])
    outcomes = passed[centers]
    size = np.bincount(group)
    hits = np.bincount(group[outcomes], minlength=len(size))
    return labels, size, hits, group, outcomes, predictions


def pooled_check():
    panels = []
    offset = 0
    for number in (3, 4, 5):
        labels, size, hits, group, outcomes, predictions = screen_panel(number)
        mask = predictions["off1"]
        quota = size//100
        expected = (quota*hits/size).sum()
        print("Panel, available, selected, passed, matched, ratio", number, size.sum(),
              quota.sum(), outcomes[mask].sum(), expected, outcomes[mask].sum()/expected)
        panels.append((labels, size, hits, group+offset, outcomes, predictions))
        offset += len(size)
    # Keep distinct strata for different grids but jointly resample matching heights.
    labels, size, hits, group, outcomes, masks = zip(*panels, strict=True)
    combined = {name: np.concatenate([panel[name] for panel in masks]) for name in masks[0]}
    compare(np.concatenate(labels), np.concatenate(size), np.concatenate(hits),
            np.concatenate(group), np.concatenate(outcomes), combined, 20261223808)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--confirm", action="store_true", help="Pool only grids 3 to 5")
    if parser.parse_args().confirm:
        pooled_check()
    else:
        compare(*screen_panel(2), SEED+1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable replay checks")
    main()
