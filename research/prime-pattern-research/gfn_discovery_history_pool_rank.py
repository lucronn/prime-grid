"""Retrospective five-sixths test using the earlier score and n=17 mask."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path

import numpy as np

import gfn_discovery_history_support as study
import gfn_discovery_history_pool as pool


TRAINING = "1b2c46130dcf55e6af82c64ff1e0f3d53111addb6c953c11efd03d0774ac3838"
JOBS = 1_564_700
HIGH = 1_415_430


def selection(raw, block, model, tables, reports, digest):
    initial = np.flatnonzero(raw & 1)
    bases = block+2+4*initial
    keys = study.priority(bases, 17)
    scores = np.zeros(len(bases), dtype=np.int64)
    for row, index in zip(model, study.cells(bases, tables), strict=True):
        scores += row[index]
    old = len(bases)-len(bases)//5
    quota = 5*len(bases)//6
    live = raw[initial] & 2 != 0
    summary = [len(bases), int(live.sum()), quota, len(reports)]
    for level, mask in enumerate((slice(None), live)):
        group, rank, priority = bases[mask], scores[mask], keys[mask]
        places = np.searchsorted(group, reports)
        assert len(group) >= quota and np.array_equal(group[places], reports)
        for by_score in (False, True):
            bit = 4 << (2*level+by_score)
            def choose(n):
                if by_score:
                    return study.rank_mask(rank, priority, n)
                return study.first(priority, n)
            previous = choose(old)
            assert np.array_equal(previous, (raw[initial[mask]] & bit) != 0)
            chosen = choose(quota)
            assert np.all(chosen[previous])
            for i in places:
                better = priority < priority[i]
                if by_score:
                    better = (rank > rank[i]) | ((rank == rank[i]) & better)
                assert chosen[i] == (np.count_nonzero(better) < quota)
            summary.append(int(chosen[places].sum()))
            digest.update(np.packbits(chosen, bitorder="little"))
    return summary


def included(rows, kept, upper):
    fraction = rows[:, 2]/rows[:, 0]
    loaded = JOBS/pool.MEAN
    take = np.minimum(fraction, upper/pool.MEAN)
    return sum(kept*take/fraction+(rows[:, 3]-kept)*(loaded-take)/(1-fraction))


def evaluate(path):
    masks = np.memmap(path, dtype=np.uint8, mode="r")
    assert sha256(masks).hexdigest() == study.FROZEN
    tables = study.lookup()
    model = study.fit(tables)
    assert sha256(model).hexdigest() == TRAINING
    # The original intersection verifies the reports against the screen.
    prior = study.intersection(path)
    reports = study.positives(17, [])
    digest = sha256()
    rows = []
    for i, block in enumerate(range(study.LOW, study.HIGH, study.history.BLOCK)):
        offset = (block-study.LOW)//4
        panel = masks[offset:offset+study.WIDTH]
        subset = reports[(reports >= block) & (reports < block+study.history.BLOCK)]
        row = selection(panel, block, model, tables, subset, digest)
        assert prior[i][1:3] == tuple(row[:2]) and prior[i][4] == len(subset)
        rows.append(row)
    data = np.asarray(rows)
    totals = data.sum(axis=0)
    print("Selection digest", digest.hexdigest())
    print("Common, extended, quota, reports and four counts", *totals)
    assert len(data) == 48 and totals[3] == 309
    print("Uniform expected hits", JOBS*totals[3]/pool.MEAN)
    draws = np.random.default_rng(20261223115).integers(48, size=(16_383, 48))
    gates = []
    for j, name in enumerate(study.STAGES):
        size = data[:, j//2]
        kept = data[:, 4+j]
        whole = data[:, 3]
        expected = whole*data[:, 2]/size
        trials = list(zip(map(int, size), map(int, data[:, 2]), map(int, whole)))
        mean, prob = study.history.shuffle(trials, int(kept.sum()))
        assert abs(mean-expected.sum()) < 1e-10
        lift = kept.sum()/mean
        sample = kept[draws].sum(axis=1)/expected[draws].sum(axis=1)
        lower, upper = np.quantile(sample, [.025, .975])
        missed = whole-kept
        usable = whole >= 2
        counts = missed[usable]
        twice = sum(counts*(counts-1)/(whole[usable]-1))/counts.sum()
        print(name, "kept, expected, lift, 95% interval, upper p, second miss",
              kept.sum(), mean, lift, lower, upper, prob, twice)
        print("Mixed, high first", included(data, kept, HIGH), included(data, kept, JOBS))
        if j == 1:
            gates.append(kept.sum()/totals[3] > .877 and lower > 1.0524)
        if j == 3:
            gates.append(lift > 1.0524 and lower > 1.0524)
    print("Score gates before and after, beat direct control", *gates, totals[5] > totals[6])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep mask and report checks enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("masks", type=Path)
    study.ctx.prec = 160
    evaluate(parser.parse_args().masks)
