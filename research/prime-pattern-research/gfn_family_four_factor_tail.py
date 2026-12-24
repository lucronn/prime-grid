"""Test out-of-fold shared-factor scores on public screens and proved small cases."""

from argparse import ArgumentParser
from hashlib import sha256
from math import prod
from pathlib import Path
from time import process_time

import numpy as np

from gfn_family_four_even import axes
from gfn_family_four_even_census import REFERENCE
from gfn_family_four_even_order import load
from gfn_family_four_lines import random_control, summary, training
from gfn_family_four_square_lines import strata
from gfn_family_four_transfer import deeper_four, member
from prime_thirteen_four_gaps import recover, reduced_panel, select_half


SEED = 20261224731
BATCH = 4096
DENOMINATOR = 1_937_681
DEFER = 405_102


def table(axis, primes):
    """Store multiplicities at the two axes instead of at millions of products."""
    powers = np.zeros((len(axis), len(primes)))
    for i, (a, factors) in enumerate(axis.items()):
        assert prod(factors) == a
        for p in factors:
            if p != 2:
                powers[i, primes[p]] += 1
    return powers


def fit(values, failed, rows, cols, left, right, rng):
    """Aggregate the centered failures on each axis, then over each prime."""
    _, group = np.unique(strata(values), return_inverse=True)
    sizes = np.bincount(group)
    rates = np.bincount(group[failed], minlength=len(sizes))/sizes
    shuffled = failed.copy()
    for part in np.split(np.argsort(group, kind="stable"), sizes.cumsum()[:-1]):
        shuffled[part] = failed[rng.permutation(part)]
    assert np.array_equal(np.bincount(group[failed]), np.bincount(group[shuffled]))

    def total(weights=None):
        a = np.bincount(rows, weights=weights, minlength=len(left))
        b = np.bincount(cols, weights=weights, minlength=len(right))
        return a @ left + b @ right

    scale = np.sqrt(1+total())
    model = np.array([total(label-rates[group])/scale for label in (failed, shuffled)])
    assert np.all(np.isfinite(model))
    return model


def score():
    board, cells, live = training()
    x, y = axes()
    primes = sorted({p for axis in (x, y) for line in axis.values() for p in line if p != 2})
    index = {p: i for i, p in enumerate(primes)}
    left, right = table(x, index), table(y, index)
    row, col = np.nonzero(board)
    values = np.asarray(list(x), dtype="<u8")[row]*np.asarray(list(y), dtype="<u8")[col]
    order = np.argsort(values)
    values = values[order]
    row, col = row[order].astype(np.int32), col[order].astype(np.int32)
    del order
    failed = board[row, col] == 1
    assert sha256(values).hexdigest() == "3fdc19bf4b7927b53421af9d65254d0ccd30dcb89cef7765118d4716ed17d129"
    assert np.array_equal(values[~failed], live)
    assert np.array_equal((row*len(y)+col)[~failed], cells)

    rng = np.random.default_rng(SEED)
    fold = (np.arange(len(values), dtype=np.int32)//BATCH) % 2
    keys = np.empty((2, len(live)), dtype=np.int64)
    for held in range(2):
        train = fold != held
        model = fit(values[train], failed[train], row[train], col[train], left, right, rng)
        marked = ~train & ~failed
        scores = (left @ model.T)[row[marked]] + (right @ model.T)[col[marked]]
        keys[:, fold[~failed] == held] = np.rint(scores.T*1e6).astype(np.int64)
        for z, expected in zip(values[marked][::4093], scores[::4093], strict=True):
            odd = int(z)//(int(z) & -int(z))
            direct = np.zeros(2)
            for i, p in enumerate(primes):
                while odd % p == 0:
                    odd //= p
                    direct += model[:, i]
            assert odd == 1 and np.allclose(direct, expected, rtol=0, atol=1e-10)
        print("Fold, number of odd primes, training and scored", held, len(primes), train.sum(), marked.sum())
    return live, keys


def prices(stock):
    """Use the original sorted batches within each valuation, before subsampling."""
    low = (stock & 127).astype(np.uint8)
    assert low.min() > 0
    powers = low & -low
    result = np.full(len(stock), -1, dtype=np.int32)
    start = 0
    for a in range(7):
        positions = np.flatnonzero(powers == 1 << a)
        result[positions] = start + np.arange(len(positions))//BATCH
        start += (len(positions)+BATCH-1)//BATCH
    assert result.min() == 0 and result.max() == start-1
    return result


def freeze(z, batches, keys, seed, passed=None):
    _, first, group = np.unique(batches, return_index=True, return_inverse=True)
    sizes = np.bincount(group)
    assert sizes.max() <= BATCH
    quota = np.diff(sizes.cumsum()*DEFER//DENOMINATOR, prepend=0)
    assert quota.sum() == len(z)*DEFER//DENOMINATOR and np.all(quota <= sizes)
    parts = np.split(np.argsort(group, kind="stable"), sizes.cumsum()[:-1])
    rng = np.random.default_rng(seed)
    for part in parts:
        rng.shuffle(part)
    orders = {"factors": -keys[0], "permuted": -keys[1], "uniform": None}
    if passed is not None:
        orders["direct"] = passed
    masks = {}
    print("Rows, batches and omitted", len(z), len(quota), quota.sum())
    for name, key in orders.items():
        start = process_time()
        masks[name] = select_half(parts, quota, group, key)
        print(name, "ranking CPU and omitted digest", process_time()-start,
              sha256(z[masks[name]]).hexdigest(), flush=True)
    _, region = np.unique(z[first] >> 30, return_inverse=True)
    return group, sizes, quota, masks, region


def evaluate(title, frozen, positive, seed):
    group, sizes, quota, masks, region = frozen
    hits = np.bincount(group[positive], minlength=len(sizes))
    expected = hits*quota/sizes
    minimum = np.maximum(0, quota-(sizes-hits)).sum()
    if title == "physical":
        assert minimum == quota.sum()-(sizes.sum()-hits.sum())
        print("Direct composites deferred at this quota", quota.sum()-minimum)
    draws, sample = random_control(sizes, hits, quota, int(region.max())+1, seed)
    print(title, "positives, matched deferred, shuffle SD, regions, best possible deferred positives",
          hits.sum(), expected.sum(), draws.std(), region.max()+1, minimum)
    print("Rule, deferred positives, negatives, retained positives, retention, tail ratio, bounds, p")
    for name, mask in masks.items():
        both = np.bincount(group[mask & positive], minlength=len(sizes))
        total = both.sum()
        fraction, low, high, p = summary(region, sample, both, expected, draws <= total)
        print(name, total, mask.sum()-total, hits.sum()-total, 1-total/hits.sum(), fraction, low, high, p)
        assert total >= minimum
        if name == "factors":
            passed = high < 1 and p < .025 and (title == "physical" or fraction <= .961)
    return passed


def main(path):
    if not __debug__:
        raise RuntimeError("enable census checks")
    start = process_time()
    live, keys = score()
    print("Training and scoring including board reconstruction CPU", process_time()-start)
    physical = freeze(live, prices(live), keys, SEED+1)
    stock = load(path, "<u8", REFERENCE[40][2])
    survivors = member(live, stock)
    assert np.array_equal(live[survivors], stock)
    screen_ok = evaluate("physical", physical, survivors, SEED+4)
    del physical
    start = process_time()
    shallow = reduced_panel(stock[::8], 4)
    i = stock.searchsorted(shallow)
    assert np.array_equal(stock[i], shallow) and np.all(i % 8 == 0)
    j = live.searchsorted(shallow)
    assert np.array_equal(live[j], shallow)
    groups = prices(stock)[i]
    scores = keys[:, j]
    before = process_time()
    passed = deeper_four(shallow)
    print("Reduced setup and direct extension CPU", before-start, process_time()-before)
    first = freeze(shallow, groups, scores, SEED+2, passed)
    second = freeze(shallow[passed], groups[passed], scores[:, passed], SEED+3)
    start = process_time()
    primes = recover(shallow, 4)
    positive = member(shallow, primes)
    assert np.array_equal(shallow[positive], primes) and np.all(passed[positive])
    print("Reduced digest recovery CPU", process_time()-start)
    evaluate("reduced14", first, positive, SEED+5)
    proof_ok = evaluate("reduced16", second, positive[passed], SEED+6)
    print("Both gates passed", screen_ok and proof_ok)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("stock", type=Path)
    main(cli.parse_args().stock)
