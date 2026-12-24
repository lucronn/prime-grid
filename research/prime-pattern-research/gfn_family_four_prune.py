"""Greedily prune a product grid using exact distinct 40-bit survivor loss."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path

import numpy as np

from gfn_family_four_even_census import REFERENCE, even
from gfn_family_four_even_order import load


FLOOR = 3_640_000
ALIGN = 16


def addresses(x, y, live):
    """A live product's original rank, or len(live) for an uncounted address."""
    table = np.empty((len(x), len(y)), dtype=np.int32)
    for start in range(0, len(x), 64):
        products = np.multiply.outer(x[start:start+64], y)
        rank = live.searchsorted(products).clip(max=len(live)-1)
        rank[products != live[rank]] = len(live)
        table[start:start+64] = rank
    return table


def deletions(table, size):
    """Yield the evolving rectangle after each deletion. Copy masks to retain them."""
    side = len(table)
    assert table.shape == (side, side) and table.size < 2**31
    count = np.bincount(table.ravel(), minlength=size+1).astype(np.int32)
    count[size] = 0
    assert count[:size].min() > 0
    # When multiplicity falls to one, the XOR is the surviving flat address.
    positions = np.zeros(size+1, dtype=np.int32)
    np.bitwise_xor.at(positions, table.ravel(), np.arange(table.size, dtype=np.int32))
    single = count[table] == 1
    costs = np.stack((single.sum(axis=1), single.sum(axis=0)))
    active = np.ones((2, side), dtype=bool)
    retained = size
    for step in range(2*side):
        axis = step % 2
        other = 1-axis
        # Both input lists are ascending. The reversed argmin takes the largest tie.
        key = side-1-int(costs[axis, ::-1].argmin())
        assert active[axis, key]
        line = table[key] if axis == 0 else table[:, key]
        opposite = np.flatnonzero(active[other] & (line != size))
        ranks = line[opposite]
        removed = key*side+opposite if axis == 0 else opposite*side+key

        # Products on a single line are distinct, so each rank changes once.
        count[ranks] -= 1
        positions[ranks] ^= removed.astype(np.int32)
        lost = opposite[count[ranks] == 0]
        assert len(lost) == costs[axis, key]
        retained -= len(lost)
        costs[other, lost] -= 1
        active[axis, key] = False
        costs[axis, key] = side+1

        newly_single = ranks[count[ranks] == 1]
        row, col = np.divmod(positions[newly_single], side)
        assert active[0, row].all() and active[1, col].all()
        assert np.array_equal(table[row, col], newly_single)
        np.add.at(costs[0], row, 1)
        np.add.at(costs[1], col, 1)
        yield axis, key, retained, active, count[:size]


def select(table, size):
    best = None
    side = len(table)
    for axis, key, retained, active, count in deletions(table, size):
        if retained < FLOOR:
            print("First rejected deletion, axis, original index, count", axis, key, retained)
            break
        if axis == 1:
            side -= 1
            if side % ALIGN == 0:
                print("Aligned side, retained", side, retained)
                best = active.copy(), count > 0
    if best is None:
        raise ValueError("No aligned grid reaches the requested survivor threshold")
    return best


def seed_counts(x, y):
    left, right = ({p for factors in axis.values() for p in factors} for axis in (x, y))
    return len(left), len(right), len(left | right), max(left | right)


def choose(live, *, audit=False):
    """Return restricted factor dictionaries and the mask on the original sorted census."""
    if live.dtype != np.dtype("<u8") or sha256(live).hexdigest() != REFERENCE[40][2]:
        raise ValueError("Expected the original sorted 40-bit survivors")
    original = even.axes()
    x, y = (np.array(list(axis), dtype="<u8") for axis in original)
    table = addresses(x, y, live)
    active, keep = select(table, len(live))
    left, right = ({v: factors for (v, factors), present in zip(axis.items(), mask, strict=True)
                    if present} for axis, mask in zip(original, active, strict=True))
    assert len(left) == len(right) and len(left) % ALIGN == 0 and keep.sum() >= FLOOR
    if audit:
        compare(x, y, live, table, active, keep)
    return left, right, keep


def enumerate_mask(x, y, live):
    """Independently search for each survivor in a sorted list of all remaining products."""
    products = np.multiply.outer(x, y).ravel()
    products.sort()
    index = products.searchsorted(live).clip(max=len(products)-1)
    return products[index] == live


def compare(x, y, live, table, active, keep):
    width = int(active[0].sum())
    assert np.array_equal(keep, enumerate_mask(x[active[0]], y[active[1]], live))
    print("Truncate high values at same width", enumerate_mask(x[:width], y[:width], live).sum())
    # Keep only each original product's earliest address.
    first = np.full(len(live)+1, table.size, dtype=np.int32)
    np.minimum.at(first, table.ravel(), np.arange(table.size, dtype=np.int32))
    row, col = np.divmod(first[:-1], len(y))
    assert np.array_equal(x[row]*y[col], live)
    preserved = active[0, row] & active[1, col]
    assert not np.any(preserved & ~keep)
    print("First addresses of selected grid, recovered by alternatives",
          preserved.sum(), (keep & ~preserved).sum())
    single = np.full_like(table, len(live))
    single[row, col] = np.arange(len(live), dtype=np.int32)
    for axis, _, retained, mask, _ in deletions(single, len(live)):
        if axis == 1 and mask[0].sum() == width:
            assert retained == (mask[0, row] & mask[1, col]).sum()
            restored = enumerate_mask(x[mask[0]], y[mask[1]], live)
            print("First-only greedy, restored coverage", retained, restored.sum())
            break


def small_controls():
    rng = np.random.default_rng(20261223823)
    checked = 0
    for side in range(2, 18):
        keys = np.arange(1, 2*side+1)
        for _ in range(8):
            x, y = (np.sort(rng.choice(keys, side, replace=False)) for _ in range(2))
            products = np.multiply.outer(x, y)
            values = np.unique(products)
            live = values[rng.random(len(values)) < .8]
            if not len(live):
                live = values[:1]
            remaining = [list(range(side)), list(range(side))]
            allowed = set(live)

            def coverage(rows, columns):
                return allowed.intersection(products[np.ix_(rows, columns)].ravel())

            for axis, key, retained, active, count in deletions(addresses(x, y, live), len(live)):
                options = []
                for candidate in remaining[axis]:
                    proposal = remaining.copy()
                    proposal[axis] = [v for v in remaining[axis] if v != candidate]
                    options.append((len(coverage(*proposal)), candidate))
                assert (retained, key) == max(options)
                remaining[axis].remove(key)
                assert np.flatnonzero(active[axis]).tolist() == remaining[axis]
                assert set(live[count > 0]) == coverage(*remaining)
                checked += 1
    print("Exhaustive small deletion decisions", checked)


def grid_seeds():
    previous = [{}, {}]
    for number in range(1, 6):
        through = [even.twist.axis(*limits, size=number*even.SIZE, max_twos=even.CAP)
                   for limits in even.twist.AXES]
        axes = [{v: factors for v, factors in axis.items() if v not in earlier}
                for axis, earlier in zip(through, previous, strict=True)]
        assert all(len(axis) == even.SIZE for axis in axes)
        print("Grid, left, right, combined seeds, largest", number, *seed_counts(*axes))
        previous = through


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path, help="Released sorted 40-bit inventory")
    args = parser.parse_args()
    live = load(args.live, "<u8", REFERENCE[40][2])
    left, right, keep = choose(live, audit=True)
    axis_keys = np.array([*left, *right], dtype="<u8")
    print("Selected side, retained, lost", len(left), keep.sum(), (~keep).sum())
    print("Selected axis digest", sha256(axis_keys).hexdigest())
    print("Retained digest", sha256(live[keep]).hexdigest())
    print("Trimmed seeds", *seed_counts(left, right), flush=True)
    small_controls()
    grid_seeds()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable census and deletion checks")
    main()
