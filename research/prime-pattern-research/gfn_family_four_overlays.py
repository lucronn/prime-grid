"""Predict the next public screening cut from overlapping row and column masks."""

from argparse import ArgumentParser
from hashlib import sha256
from math import sqrt
from pathlib import Path
from time import process_time

import numpy as np

import gfn_family_four_lines as lines


SEED = 20261223491
PEERS = 13
MISSING = -100_000_000


def scalar_matches(data, index):
    """Independent bit-mask replay of an entire strip's peer selection."""
    def mask(row):
        return int.from_bytes(np.packbits(row), "big")

    occupied = mask(data[index] > 0)
    removed = mask(data[index] == 1)
    candidates = []
    for j, values in enumerate(data):
        if j == index:
            continue
        active, lost = mask(values > 0), mask(values == 1)
        n = (occupied & active).bit_count()
        b = (removed & active).bit_count()
        c = (occupied & lost).bit_count()
        a = (removed & lost).bit_count()
        if n >= 128 and min(b, c, n-b, n-c) >= 8:
            score = (n*a-b*c)*sqrt((n-1)/(b*c*(n-b)*(n-c)))
            candidates.append((-round(1e6*score), j))
    return [j for _, j in sorted(candidates)[:PEERS]]


def partners(data, rng):
    """Find peers on one partition. Binary matrix products are small exact counts."""
    height, width = data.shape
    assert width < 1 << 24
    masks = np.ascontiguousarray(np.vstack((data > 0, data == 1)), dtype=np.float32)
    chosen = np.full((2, height, PEERS), height, dtype=np.int32)
    for start in range(0, height, 128):
        stop = min(start+128, height)
        active = masks[start:stop]
        removed = masks[height+start:height+stop]
        n, c = np.hsplit((active @ masks.T).astype(np.float64), 2)
        b, a = np.hsplit((removed @ masks.T).astype(np.float64), 2)
        valid = (n >= 128) & (b >= 8) & (c >= 8) & (n-b >= 8) & (n-c >= 8)
        valid[np.arange(stop-start), np.arange(start, stop)] = False
        denominator = np.maximum(1, b*c*(n-b)*(n-c))
        score = (n*a-b*c)*np.sqrt(np.maximum(0, n-1)/denominator)
        score = np.rint(score*1e6).astype(np.int32)
        score[~valid] = MISSING
        order = np.argsort(-score, kind="stable")[:, :PEERS]
        for local, line in enumerate(range(start, stop)):
            pool = np.flatnonzero(valid[local])
            count = min(PEERS, len(pool))
            chosen[0, line, :count] = order[local, :count]
            chosen[1, line, :count] = rng.choice(pool, count, replace=False)
    assert not np.any(chosen == np.arange(height)[None, :, None])
    for index in (0, height//5, height//2, height-1):
        found = chosen[0, index]
        assert list(found[found < height]) == scalar_matches(data, index)
    return chosen


def overlays(board):
    side = len(board)
    votes = np.zeros((2, side, side), dtype=np.int16)
    counts = np.zeros((2, side, side), dtype=np.uint8)
    digest = sha256()
    for axis, grid in enumerate((board, board.T)):
        rng = np.random.default_rng(SEED+axis)
        left, right = np.array_split(rng.permutation(side), 2)
        for train, test in ((left, right), (right, left)):
            assert not np.intersect1d(train, test).size and len(train)+len(test) == side
            peers = partners(grid[:, train], rng)
            digest.update(peers.tobytes())
            # The last row is an empty sentinel for a missing peer.
            withheld = np.vstack((grid[:, test], np.zeros(len(test), dtype=grid.dtype)))
            for arm, selected in enumerate(peers):
                value = np.zeros((side, len(test)), dtype=np.int16)
                coverage = np.zeros_like(value, dtype=np.uint8)
                for index in selected.T:
                    cells = withheld[index]
                    value += (cells == 2)-9*(cells == 1)
                    coverage += cells > 0
                for i in range(0, side, 37):
                    j = (i*17+11) % len(test)
                    at = [int(grid[p, test[j]]) for p in selected[i] if p < side]
                    assert value[i, j] == at.count(2)-9*at.count(1)
                    assert coverage[i, j] == len(at)-at.count(0)
                vote_grid = votes[arm] if axis == 0 else votes[arm].T
                count_grid = counts[arm] if axis == 0 else counts[arm].T
                vote_grid[:, test] += value
                count_grid[:, test] += coverage
            print("Axis, withheld width, strips with 13 peers, max peer uses", axis, len(test),
                  int(np.sum(peers[0, :, -1] < side)), np.bincount(peers[0].ravel())[:side].max())
    print("Peer digest", digest.hexdigest())
    assert counts.max() <= 2*PEERS
    scores = []
    for value, coverage in zip(votes, counts, strict=True):
        print("Cells without peers, mean coverage", np.sum((coverage == 0) & (board > 0)),
              round(float(coverage[board > 0].mean()), 5))
        scale = np.sqrt(np.maximum(coverage, 1).astype(float))
        scores.append(np.rint(value*(1e6/scale)).astype(np.int32).ravel())
    return scores


def rankings(values, positions, scores):
    rng = np.random.default_rng(SEED+2)
    low = (values & 127).astype(np.int32)
    labels, group = np.unique((values >> 30).astype(np.int32)*128+(low & -low),
                              return_inverse=True)
    group = group.astype(np.int32)
    members = np.argsort(group, kind="stable").astype(np.int32)
    parts = np.split(members, np.cumsum(np.bincount(group))[:-1])
    for part in parts:
        rng.shuffle(part)
    predictions = {}
    for name, score in zip(("shuffle", "matched", "random-peers"), (None, *scores), strict=True):
        selected = np.zeros(len(values), dtype=bool)
        for part in parts:
            order = part
            if score is not None:
                order = part[np.argsort(-score[positions[part]], kind="stable")]
            selected[order[:len(part)//2]] = True
        predictions[name] = np.packbits(selected)
    print("Frozen", len(values), sha256(b"".join(predictions.values())).hexdigest())
    return labels//128, group, predictions


def same_band(board, scores, live):
    x, y = (np.array(list(axis), dtype="<u8") for axis in lines.grid.axes())
    positions = np.flatnonzero(board)
    row, col = np.divmod(positions, len(y))
    values = x[row]*y[col]
    del row, col
    order = np.argsort(values)
    positions, values = positions[order], values[order]
    assert np.all(values[1:] > values[:-1])
    passed = board.ravel()[positions] == 2
    assert np.array_equal(values[passed], live)
    heights, group, predictions = rankings(values, positions, scores)
    size = np.bincount(group)
    quota = size//2
    hits = np.bincount(group[passed], minlength=len(size))
    expected = quota*hits/size
    blocks, region = np.unique(heights, return_inverse=True)
    draws, sample = lines.random_control(size, hits, quota, len(blocks), SEED+3)
    print("Descriptive 32 to 36, quota, matched, direct", quota.sum(),
          expected.sum(), np.minimum(quota, hits).sum())
    for name, packed in predictions.items():
        selected = np.unpackbits(packed, count=len(values)).view(bool)
        assert np.array_equal(np.bincount(group[selected], minlength=len(size)), quota)
        both = np.bincount(group[selected & passed], minlength=len(size))
        count = both.sum()
        print(name, count, count/hits.sum(),
              *lines.summary(region, sample, both, expected, draws >= count),
              *lines.summary(region, sample, hits-both, hits-expected, draws <= count))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path, help="Released sorted 40-bit survivors")
    args = parser.parse_args()
    board, positions, live = lines.training()
    start = process_time()
    scores = overlays(board)
    features = process_time()-start
    begin = process_time()
    predictions = rankings(live, positions, scores)
    print("Feature and ranking CPU", features, process_time()-begin)
    same_band(board, scores, live)
    del board, scores, positions
    print("Transfer 36 to 40")
    lines.assess(args.live, live, *predictions, {})


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    main()
