"""A fixed reflected-spacing rule on two disjoint miniature grid samples."""

from math import log, prod, sqrt
from time import process_time

import numpy as np
from flint import fmpz


GRIDS = 4096
SIDE = 8
HALO = 3
WIDTH = SIDE+2*HALO
LIMIT = 4096
ORIGIN = 1031
WHEEL = prod((2, 3, 5, 7, 11, 13, 17))
PUBLIC = (19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67,
          71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127)
DIRECTIONS = ((0, 1), (1, 0), (1, 1), (1, -1))


def stream(band, index):
    return np.random.Generator(np.random.PCG64([20261220, ORIGIN, band, index]))


def core(grid):
    return grid[:, HALO:-HALO, HALO:-HALO].reshape(len(grid), -1)


def draw(band):
    rows = np.arange(GRIDS*WIDTH, dtype=np.int64)
    x = stream(band, 0).integers(LIMIT, size=len(rows))
    start = (1 << band)+2*LIMIT*rows+x
    assert np.all(np.diff(start) >= WIDTH)
    assert int(start[-1])+WIDTH < 1 << (band+1)
    assert ORIGIN+WHEEL*(int(start[-1])+WIDTH) < 2**63
    labels = ORIGIN+WHEEL*(start[:, None]+np.arange(WIDTH))
    labels = labels.reshape(GRIDS, WIDTH, WIDTH)
    mask = np.ones(labels.shape, dtype=bool)
    for p in PUBLIC:
        mask &= labels % p != 0
    return core(labels), mask, core(mask)


def spacing(mask):
    """Weight reflected survivor pairs along four lines through each center."""
    bits = mask.astype(np.int16)

    def shifted(y, x):
        row, col = HALO+y, HALO+x
        return bits[:, row:row+SIDE, col:col+SIDE]

    score = np.zeros((len(mask), SIDE, SIDE), dtype=np.int16)
    for dy, dx in DIRECTIONS:
        for r in range(1, HALO+1):
            left = shifted(-r*dy, -r*dx)
            right = shifted(r*dy, r*dx)
            score += (4-r)*(left+right+3*left*right)
    return score


def ranking(live, band, index, score=None):
    n = live.shape[1]
    ranks = stream(band, index).permuted(np.broadcast_to(np.arange(n), live.shape), axis=1)
    if score is not None:
        ranks -= n*score.reshape(live.shape)
    ranks[~live] = n
    return np.argsort(ranks, axis=1)


def take(array, indices):
    return np.take_along_axis(array, indices, axis=1)


def prime(values):
    flat = np.fromiter((fmpz(i).is_prime() for i in values.ravel().tolist()),
                       dtype=bool, count=values.size)
    return flat.reshape(values.shape)


def pair_check(labels, selected, valid):
    result = np.zeros_like(valid)
    result[valid] = prime(take(labels, selected)[valid])
    return result


def controls():
    mask = stream(0, 0).integers(2, size=(16, WIDTH, WIDTH), dtype=np.int8)
    mask[0] = 0
    mask[1] = 1
    expected = spacing(mask)
    assert np.all(expected[0] == 0) and np.all(expected[1] == 120)
    for axis in (1, 2, (1, 2)):
        assert np.array_equal(spacing(np.flip(mask, axis)), np.flip(expected, axis))
    assert np.array_equal(spacing(mask.transpose(0, 2, 1)), expected.transpose(0, 2, 1))
    for j, y, x in np.ndindex(expected.shape):
        value = 0
        for dy, dx in DIRECTIONS:
            for r in range(1, 4):
                hits = sum(int(mask[j, y+HALO+t*dy, x+HALO+t*dx]) for t in (-r, r))
                value += (4-r)*(0, 1, 5)[hits]
        assert value == expected[j, y, x]
    live = core(mask).astype(bool)
    live[2] = False
    live[2, 17] = True
    order = ranking(live, 0, 1, expected)
    assert not take(live, order)[0].any() and order[2, 0] == 17
    print("synthetic reference and symmetry checks", expected.size, 4*expected.size)


def report(band):
    begin = process_time()
    labels, mask, live = draw(band)
    n = live.sum(axis=1)
    valid = np.arange(2) < n[:, None]
    ready = process_time()
    scored = ranking(live, band, 1, spacing(mask))[:, :2]
    ranked = process_time()
    random = ranking(live, band, 2)[:, :2]
    sampled = process_time()
    assert np.array_equal(take(live, scored), valid)
    assert np.array_equal(take(live, random), valid)

    start = process_time()
    picked = pair_check(labels, scored, valid)
    checked = process_time()
    baseline = pair_check(labels, random, valid)
    tested = process_time()
    truth = prime(labels)
    complete = process_time()
    assert not (truth & ~live).any()
    assert np.array_equal(take(truth, scored), picked)
    assert np.array_equal(take(truth, random), baseline)

    # Permute the labels over the same eligible centers, holding winners fixed.
    permutation = ranking(live, band, 3)
    ordinals = take(live.cumsum(axis=1)-1, scored)
    shuffled = take(truth, take(permutation, ordinals)) & valid
    p = truth.sum(axis=1)
    miss = (n-p)*(n-p-1)
    q = np.where(n >= 2, 1-miss/np.maximum(1, n*(n-1)), p > 0)
    expected = p*np.minimum(n, 2)/np.maximum(n, 1)
    delta = picked.any(axis=1)-q
    half = 1.96*delta.std(ddof=1)/sqrt(GRIDS)
    width = sqrt(2*log(80)/GRIDS)
    print("band, grids, eligible, primes, minimum list", band, GRIDS, n.sum(), p.sum(), n.min())
    for name, selected in (("score", picked), ("random", baseline), ("shuffle", shuffled)):
        print(name, "grid wins, prime choices", selected.any(axis=1).sum(), selected.sum())
    print("exact random wins, prime choices, count enrichment",
          q.sum(), expected.sum(), picked.sum()/expected.sum())
    print("win excess, 95% endpoints, simultaneous radius",
          delta.mean(), delta.mean()-half, delta.mean()+half, width)
    print("CPU grid, score, random, scored checks, random checks, all labels",
          ready-begin, ranked-ready, sampled-ranked, checked-start, tested-checked, complete-tested)
    print("CPU charged score, random", ranked-begin+checked-start,
          ready-begin+sampled-ranked+tested-checked)
    return delta.mean()-half > 0


if __name__ == "__main__":
    controls()
    results = [report(band) for band in (32, 42)]
    print("passes both bands", all(results))
