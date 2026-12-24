"""Rank local numerical spacing on released fourth-power survivors."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from math import isclose
from pathlib import Path
from random import Random
from time import process_time

import numpy as np

from gfn_family_four_lines import assess, training


SEED = 20261223108
RADIUS = 6


def metrics(z):
    """Return the four scores for complete windows in numerical order."""
    count = len(z)-2*RADIUS
    assert count > 0 and np.all(z[:-1] < z[1:]) and z[-1] < 2**42

    def shift(k):
        start = RADIUS+k
        return z[start:start+count]

    middle = shift(0)
    yield "nearest", np.minimum(middle-shift(-1), shift(1)-middle)
    span = shift(RADIUS)-shift(-RADIUS)
    yield "span", span
    mismatch = np.zeros(count, dtype=np.int64)
    radii = np.zeros_like(mismatch)
    for k in range(1, RADIUS+1):
        left = middle-shift(-k)
        right = shift(k)-middle
        mismatch += np.abs(left-right)
        radii += left+right
    yield "mirror", mismatch/radii
    del mismatch, radii
    total = np.zeros(count, dtype=np.float64)
    for k in range(-RADIUS, RADIUS):
        total += np.square(shift(k+1)-shift(k), dtype=np.float64)
    yield "irregularity", total/np.square(span, dtype=np.float64)


def scalar(window):
    gaps = [b-a for a, b in zip(window, window[1:])]
    left = [window[6]-x for x in reversed(window[:6])]
    right = [x-window[6] for x in window[7:]]
    mismatch = sum(abs(a-b) for a, b in zip(left, right, strict=True))
    return (min(gaps[5:7]), sum(gaps), Fraction(mismatch, sum(left+right)),
            Fraction(sum(x*x for x in gaps), sum(gaps)**2))


def rankings(live):
    z = live.astype(np.int64)
    assert np.array_equal(live, z)
    points = [0, len(z)-13]+Random(SEED).sample(range(len(z)-12), 1000)
    oracle = {i: scalar(z[i:i+13].tolist()) for i in points}
    rng = np.random.default_rng(SEED)
    twos = z & -z
    assert np.all(twos <= 64)
    labels, group = np.unique((z >> 30)*128+twos, return_inverse=True)
    group = group.astype(np.int32)
    cases = np.argsort(group, kind="stable").astype(np.int32)
    strata = np.split(cases, np.cumsum(np.bincount(group))[:-1])
    for part in strata:
        rng.shuffle(part)

    def top(score=None):
        selected = np.zeros(len(z), dtype=bool)
        for part in strata:
            order = part if score is None else part[np.argsort(score[part], kind="stable")]
            selected[order[:len(order)//2]] = True
        return np.packbits(selected)

    predictions = {"random": top()}
    scores = np.full(len(z), np.inf)
    for j, (name, values) in enumerate(metrics(z)):
        assert np.isfinite(values).all() and values.min() >= 0
        assert all(isclose(values[i], float(row[j]), rel_tol=2e-15) for i, row in oracle.items())
        scores[RADIUS:-RADIUS] = values
        predictions[name] = top(scores)
    print("Frozen rankings", sha256(b"".join(predictions.values())).hexdigest())
    return labels//128, group, predictions


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path, help="Public sorted 40-bit survivors")
    args = parser.parse_args()
    assert scalar(list(range(13))) == (1, 12, 0, Fraction(1, 12))
    assert scalar([0, 1, 2, 3, 4, 5, 6, 8, 10, 12, 14, 16, 18])[2] == Fraction(1, 3)
    board, positions, live = training()
    del board, positions
    start = process_time()
    frozen = rankings(live)
    print("Ranking CPU", process_time()-start)
    assess(args.live, live, *frozen, {})


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable replay checks")
    main()
