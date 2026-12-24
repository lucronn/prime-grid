"""Replay line-density forecasts on the public fourth-power candidate grid."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from time import process_time

import numpy as np

import gfn_family_four_even as grid
import gfn_family_four_even_census_check as census
from gfn_family_four_even_census import REFERENCE
from gfn_family_four_even_order import load

DIRECTIONS = {"row": (0, 1), "column": (1, 0), "down": (1, 1), "up": (1, -1)}
SEED = 20261223820


def coordinates(x, y, values):
    """Give each distinct product its earliest address, even across row batches."""
    side = len(y)
    missing = len(x)*side
    first = np.full(len(values), missing, np.int32)
    for start in range(0, len(x), 64):
        batch = np.multiply.outer(x[start:start+64], y).ravel()
        pos = values.searchsorted(batch).clip(max=len(values)-1)
        found = np.flatnonzero(values[pos] == batch)
        np.minimum.at(first, pos[found], start*side+found)
    assert first.max() < missing
    assert np.array_equal(x[first//side]*y[first%side], values)
    return first


def training():
    initial = grid.screen()
    x, y = (np.array(list(axis), dtype="<u8") for axis in grid.axes())
    ts = [t for t in census.progression() if 256 <= t < 4096]
    hits = census.direct(x, y, ts)
    assert sha256(hits).hexdigest() == REFERENCE[36][1]
    keep = np.ones(len(initial), dtype=bool)
    keep[census.positions(hits, x, y, initial)] = False
    del hits
    live = initial[keep]
    assert sha256(live).hexdigest() == REFERENCE[36][2]
    first = coordinates(x, y, initial)
    board = np.zeros((len(x), len(y)), dtype=np.uint8)
    board.flat[first] = 1+keep.astype(np.uint8)
    assert np.count_nonzero(board) == len(initial)
    assert np.count_nonzero(board == 2) == len(live)
    print("32 and 36 bits, address digest", len(initial), len(live), sha256(first).hexdigest())
    return board, first[keep], live


def counts(mask, cell, direction, local):
    """Count occupied neighbors along one line, excluding the center."""
    side = len(mask)
    dr, dc = direction
    if local:
        padded = np.pad(mask, 6)
        total = np.zeros_like(mask, dtype=np.uint8)
        for step in range(-6, 7):
            if step:
                i, j = 6+dr*step, 6+dc*step
                total += padded[i:i+side, j:j+side]
        return total.ravel()[cell].astype(np.int32)
    row, col = np.divmod(cell, side)
    if dr == 0:
        total = mask.sum(axis=1, dtype=np.int32)[row]
    elif dc == 0:
        total = mask.sum(axis=0, dtype=np.int32)[col]
    else:
        # For the rising lines reverse the column coordinate.
        if dc < 0:
            mask = mask[:, ::-1]
            col = side-1-col
        sizes = np.array([mask.diagonal(i).sum() for i in range(1-side, side)], np.int32)
        total = sizes[col-row+side-1]
    return total-1


def checked_counts(board, cell, direction, local):
    eligible = counts(board > 0, cell, direction, local)
    survived = counts(board == 2, cell, direction, local)
    assert np.all((0 <= survived) & (survived <= eligible))
    side = len(board)
    dr, dc = direction
    radius = 6 if local else side-1
    step = np.arange(-radius, radius+1)
    step = step[step != 0]
    for i in range(0, len(cell), 8191 if side > 32 else 1):
        row, col = divmod(int(cell[i]), side)
        r, c = row+step*dr, col+step*dc
        valid = (0 <= r) & (r < side) & (0 <= c) & (c < side)
        neighbors = board[r[valid], c[valid]]
        assert eligible[i] == np.count_nonzero(neighbors)
        assert survived[i] == np.count_nonzero(neighbors == 2)
    return eligible, survived


def controls():
    board = np.random.default_rng(17).integers(0, 3, (21, 21), dtype=np.uint8)
    for direction in DIRECTIONS.values():
        for local in (False, True):
            checked_counts(board, np.flatnonzero(board == 2), direction, local)
    x = np.arange(1, 80)
    assert coordinates(x, np.array([1, 2, 3]), np.array([1, 6, 78])).tolist() == [0, 5, 77]


def complete_lines(board, cell, direction):
    """Intersect 13 translated masks on the interior rectangle only."""
    dr, dc = direction
    top = 6*abs(dr)
    left = 6*abs(dc)
    rows = len(board)-2*top
    cols = len(board)-2*left
    complete = np.zeros_like(board, dtype=bool)
    centers = complete[top:top+rows, left:left+cols]
    centers[:] = True
    for step in range(-6, 7):
        i, j = top+step*dr, left+step*dc
        centers &= board[i:i+rows, j:j+cols] == 2
    return complete.ravel()[cell]


def rankings(board, cell, live):
    rng = np.random.default_rng(SEED)
    low = (live & 127).astype(np.int32)
    strata = (live >> 30).astype(np.int32)*128+(low & -low)
    labels, group = np.unique(strata, return_inverse=True)
    group = group.astype(np.int32)
    boundaries = np.cumsum(np.bincount(group))[:-1]
    members = np.argsort(group, kind="stable").astype(np.int32)
    groups = np.split(members, boundaries)
    for part in groups:
        rng.shuffle(part)

    def top(score):
        selected = np.zeros(len(live), dtype=bool)
        for part in groups:
            order = part if score is None else part[np.argsort(-score[part], kind="stable")]
            selected[order[:len(order)//2]] = True
        return np.packbits(selected)

    predictions = {"random": top(None)}
    complete = {}
    probability = len(cell)/np.count_nonzero(board)
    for direction, delta in DIRECTIONS.items():
        for local in (False, True):
            start = process_time()
            n, a = checked_counts(board, cell, delta, local)
            score = (a-probability*n)/np.sqrt(np.maximum(1, n))
            key = direction+("-13" if local else "-full")
            predictions[key] = top(np.rint(score*1e6).astype(np.int32))
            if local:
                full = a == 12
                assert np.array_equal(full, complete_lines(board, cell, delta))
                complete[direction] = np.packbits(full)
            print(key, "empty, CPU", np.count_nonzero(n == 0), process_time()-start)
    digest = sha256()
    for packed in predictions.values():
        digest.update(packed)
    print("Frozen predictions", digest.hexdigest())
    complete["union"] = np.bitwise_or.reduce(list(complete.values()))
    print("Frozen lines", sha256(b"".join(complete.values())).hexdigest())
    return labels//128, group, predictions, complete


def random_control(size, hits, quota, blocks, seed):
    rng = np.random.default_rng(seed)
    draws = np.zeros(19999, dtype=np.int64)
    for m, good, k in zip(size, hits, quota, strict=True):
        if k:
            draws += rng.hypergeometric(good, m-good, k, size=len(draws))
    return draws, rng.integers(blocks, size=(9999, blocks))


def summary(region, sample, actual, expected, tail):
    numerator = np.bincount(region, weights=actual)[sample].sum(axis=1)
    denominator = np.bincount(region, weights=expected)[sample].sum(axis=1)
    assert denominator.min() > 0
    bounds = np.quantile(numerator/denominator, [.025, .975])
    return actual.sum()/expected.sum(), *bounds, (1+tail.sum())/20000


def assess(path, live, heights, group, predictions, complete):
    survivors = load(path, "<u8", REFERENCE[40][2])
    passed = np.zeros(len(live), dtype=bool)
    passed[live.searchsorted(survivors)] = True
    assert np.array_equal(live[passed], survivors)
    size = np.bincount(group)
    quota = size//2
    hits = np.bincount(group[passed], minlength=len(size))
    expected = quota*hits/size
    print("Strata, quota, expected, direct, all removals", len(size), quota.sum(),
          expected.sum(), np.minimum(hits, quota).sum(), len(live)-len(survivors))
    blocks, region = np.unique(heights, return_inverse=True)
    draws, sample = random_control(size, hits, quota, len(blocks), SEED+1)
    print("Blocks, shuffle mean and SD", len(blocks), draws.mean(), draws.std())
    print("rule, selected hits, recall, lift, interval, upper p, complement lift, interval, p")
    for name, packed in predictions.items():
        selected = np.unpackbits(packed, count=len(live)).view(bool)
        assert np.array_equal(np.bincount(group[selected], minlength=len(size)), quota)
        both = np.bincount(group[selected & passed], minlength=len(size))
        count = both.sum()
        result = [name, int(count), count/hits.sum()]
        result.extend(summary(region, sample, both, expected, draws >= count))
        result.extend(summary(region, sample, hits-both, hits-expected, draws <= count))
        print(*result)

    print("complete lines, quota, hits, matched, direct, lift, interval, upper p")
    for seed, (name, packed) in enumerate(complete.items(), SEED+2):
        selected = np.unpackbits(packed, count=len(live)).view(bool)
        quota = np.bincount(group[selected], minlength=len(size))
        both = np.bincount(group[selected & passed], minlength=len(size))
        expected = quota*hits/size
        draws, sample = random_control(size, hits, quota, len(blocks), seed)
        print(name, quota.sum(), both.sum(), expected.sum(), np.minimum(hits, quota).sum(),
              *summary(region, sample, both, expected, draws >= both.sum()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path, help="Released 40-bit candidate list")
    args = parser.parse_args()
    controls()
    grid32, position, live36 = training()
    start = process_time()
    forecasts = rankings(grid32, position, live36)
    print("All rankings CPU", process_time()-start)
    assess(args.live, live36, *forecasts)
