"""Test a full 13-cell line combined with high density in the surrounding square."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path

import numpy as np

from gfn_family_four_lines import (
    DIRECTIONS, REFERENCE, complete_lines, load, random_control, summary, training,
)


SEED = 20261223787
LINE_DIGEST = "722265acd364b06090a592628bd1a9f336833ebedd67603321a02c1c7d4cb897"


def interior_lines(board, positions, *, archived=True):
    lines = [complete_lines(board, positions, delta) for delta in DIRECTIONS.values()]
    union = np.logical_or.reduce(lines)
    if archived:
        digest = sha256(b"".join(np.packbits(mask) for mask in [*lines, union]))
        assert digest.hexdigest() == LINE_DIGEST and union.sum() == 237366
    centers = np.flatnonzero(union)
    row, col = np.divmod(positions[centers], len(board))
    inside = (row >= 6) & (col >= 6) & (row < len(board)-6) & (col < len(board)-6)
    return centers[inside], row[inside], col[inside]


def square_counts(mask, row, col):
    """Count the entire window and its 120 cells away from the four center lines."""
    table = np.zeros((len(mask)+1, len(mask)+1), dtype=np.int32)
    np.cumsum(mask, axis=0, dtype=np.int32, out=table[1:, 1:])
    np.cumsum(table, axis=1, out=table)
    total = (table[row+7, col+7] - table[row-6, col+7]
             - table[row+7, col-6] + table[row-6, col-6])
    off = total - mask[row, col]
    for dr, dc in DIRECTIONS.values():
        for step in range(-6, 7):
            if step:
                off -= mask[row+step*dr, col+step*dc]
    assert np.all((0 <= off) & (off <= 120) & (off <= total) & (total <= 169))
    return total, off


def checked_counts(mask, row, col):
    total, off = square_counts(mask, row, col)
    offsets = range(-6, 7)
    outside = [(i, j) for i in offsets for j in offsets if i*j and abs(i) != abs(j)]
    assert len(outside) == 120
    sample = np.random.default_rng(SEED).choice(len(row), min(1000, len(row)), replace=False)
    for index in [*sample, total.argmax(), off.argmax(), off.argmin()]:
        r, c = int(row[index]), int(col[index])
        assert total[index] == mask[r-6:r+7, c-6:c+7].sum()
        assert off[index] == sum(int(mask[r+i, c+j]) for i, j in outside)
    return total, off


def strata(values):
    low = (values & 127).astype(np.int32)
    assert low.min() > 0
    return (values >> 30).astype(np.int32)*128 + (low & -low)


def forecasts(board, positions, live):
    centers, row, col = interior_lines(board, positions)
    _, present = checked_counts(board > 0, row, col)
    total, survived = checked_counts(board == 2, row, col)
    assert np.all(present >= survived) and total.min() >= 13
    prob = len(live)/np.count_nonzero(board)
    score = (survived-prob*present)/np.sqrt(np.maximum(1, present))
    score = np.rint(1e6*score).astype(np.int32)
    labels, group = np.unique(strata(live[centers]), return_inverse=True)
    boundaries = np.cumsum(np.bincount(group))[:-1]
    rng = np.random.default_rng(SEED)
    quotas = {"random10": 10, "raw10": 10, "off1": 1, "off10": 10, "off50": 50}
    predictions = {name: np.zeros(len(centers), dtype=bool) for name in quotas}
    for part in np.split(np.argsort(group, kind="stable"), boundaries):
        rng.shuffle(part)
        raw = part[np.argsort(-total[part], kind="stable")]
        adjusted = part[np.argsort(-score[part], kind="stable")]
        predictions["random10"][part[:len(part)//10]] = True
        predictions["raw10"][raw[:len(part)//10]] = True
        for percent in (1, 10, 50):
            predictions[f"off{percent}"][adjusted[:len(part)*percent//100]] = True
    for name, percent in quotas.items():
        selected = np.bincount(group[predictions[name]], minlength=len(labels))
        assert np.array_equal(selected, np.bincount(group)*percent//100)
    densest = total == total.max()
    digest = sha256(centers.astype("<u8"))
    for mask in [*predictions.values(), densest]:
        digest.update(np.packbits(mask))
    print("Interior centers, strata, peak, ties", len(centers), len(labels),
          total.max(), densest.sum())
    print("Frozen centers and masks", digest.hexdigest(), flush=True)
    return centers, labels, group, predictions, densest


def compare(labels, size, hits, group, passed, predictions, seed):
    blocks, region = np.unique(labels//128, return_inverse=True)
    cache = {}
    print("Blocks, available, passed", len(blocks), size.sum(), hits.sum())
    print("Rule, centers, passed, matched, direct, ratio, lower, upper, upper p")
    for name, mask in predictions.items():
        quota = np.bincount(group[mask], minlength=len(size))
        both = np.bincount(group[mask & passed], minlength=len(size))
        key = quota.tobytes()
        if key not in cache:
            cache[key] = random_control(size, hits, quota, len(blocks), seed+len(cache))
        draws, sample = cache[key]
        expected = quota*hits/size
        direct = np.minimum(quota, hits).sum()
        result = summary(region, sample, both, expected, draws >= both.sum())
        print(name, quota.sum(), both.sum(), expected.sum(), direct, *result)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path, help="Public 40-bit survivor file")
    args = parser.parse_args()
    small = np.random.default_rng(SEED).random((29, 29)) < .7
    row, col = np.indices((17, 17))
    checked_counts(small, row.ravel()+6, col.ravel()+6)
    board, positions, live = training()
    centers, labels, group, predictions, densest = forecasts(board, positions, live)
    del board, positions
    endpoint = load(args.live, "<u8", REFERENCE[40][2])
    passed = np.zeros(len(live), dtype=bool)
    passed[live.searchsorted(endpoint)] = True
    assert np.array_equal(live[passed], endpoint)
    outcomes = passed[centers]
    print("Passed at maximum", outcomes[densest].sum())
    size = np.bincount(group)
    hits = np.bincount(group[outcomes], minlength=len(size))
    compare(labels, size, hits, group, outcomes, predictions, SEED+1)

    # Use the same actual selection against all rows, preserving its stratum counts.
    all_labels, all_group = np.unique(strata(live), return_inverse=True)
    assert np.array_equal(all_labels[all_group[centers]], labels[group])
    size = np.bincount(all_group)
    hits = np.bincount(all_group[passed], minlength=len(size))
    compare(all_labels, size, hits, all_group[centers], outcomes,
            {"all-off10": predictions["off10"]}, SEED+4)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable replay checks")
    main()
