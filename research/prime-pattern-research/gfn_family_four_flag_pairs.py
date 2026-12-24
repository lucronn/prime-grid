"""Fit additive and pairwise rules to the existing 17 grid flags across height blocks."""

from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path

import numpy as np

from gfn_family_four_flags import H, N, PICKS, SEED, lines, reconstruct


def panel():
    live, heights, group, _, rules = reconstruct()
    key = np.zeros(N, dtype=np.int32)
    for bits in rules[17]:
        key *= 2
        key += np.unpackbits(bits, count=N)
    codes, index = np.unique(key, return_inverse=True)
    assert len(codes) == 30893
    signs = 2.0*((codes[:, None] >> np.arange(16, -1, -1)) & 1)-1
    design = np.empty((len(codes), 153))
    design[:, :17] = signs
    for k, (i, j) in enumerate(combinations(range(17), 2), 17):
        design[:, k] = signs[:, i]*signs[:, j]
    return live, heights, group, index.astype(np.int32), design


def fit(parts, index, design, passed, train, size):
    """Project out training intercepts by subtracting stratum totals from the Gram matrix."""
    cells, width = design.shape
    count = np.zeros(cells)
    sums = np.zeros((len(parts), width))
    for j in np.flatnonzero(train):
        bins = np.bincount(index[parts[j]], minlength=cells)
        count += bins
        sums[j] = bins @ design
    n = size[train].sum()
    assert count.sum() == n
    mean = sums/size[:, None]
    gram = design.T @ (design*count[:, None])-sums.T @ mean
    gram += .01*n*np.eye(width)
    assert np.allclose(gram, gram.T)
    fitted = []
    for outcome in passed:
        hits = np.zeros(cells)
        totals = np.zeros(len(parts))
        for j in np.flatnonzero(train):
            part = parts[j]
            success = index[part[outcome[part]]]
            hits += np.bincount(success, minlength=cells)
            totals[j] = len(success)
        rhs = design.T @ hits-mean.T @ totals
        models = []
        for d in (17, width):
            x = design[:, :d]
            beta = np.linalg.solve(gram[:d, :d], rhs[:d])
            scores = x @ beta
            # Check all score equations using individual residuals and fitted intercepts.
            residual = np.zeros(cells)
            for j in np.flatnonzero(train):
                part = parts[j]
                values = outcome[part]-scores[index[part]]
                values -= values.mean()
                assert abs(values.sum()) < 1e-8
                residual += np.bincount(index[part], weights=values, minlength=cells)
            assert np.max(np.abs(x.T @ residual/n-.01*beta)) < 1e-10
            models.append(scores.round(12))
        fitted.append(models)
    return np.asarray(fitted)


def main(path):
    live, heights, group, index, design = panel()
    survivors = lines.load(path, "<u8", lines.REFERENCE[40][2])
    passed = np.zeros(N, bool)
    passed[live.searchsorted(survivors)] = True
    assert np.array_equal(live[passed], survivors) and passed.sum() == H
    blocks, region = np.unique(heights, return_inverse=True)
    assert (len(heights), len(blocks)) == (343, 49)
    odd = (heights & 1).astype(bool)
    size = np.bincount(group)
    quota = size//2
    assert quota.sum() == PICKS
    expected = quota*np.bincount(group[passed])/size
    parts = np.split(np.argsort(group, kind="stable"), size.cumsum()[:-1])
    ties = np.random.default_rng(SEED+1)
    shuffle = np.random.default_rng(SEED+3)
    placebo = passed.copy()
    for part in parts:
        ties.shuffle(part)
        placebo[part] = shuffle.permutation(passed[part])
    assert np.array_equal(np.bincount(group[passed]), np.bincount(group[placebo]))
    outcomes = (passed, placebo)
    # Index by test parity. Training and evaluation strata are disjoint.
    scores = [fit(parts, index, design, outcomes, train, size) for train in (odd, ~odd)]
    sample = np.random.default_rng(SEED+2).integers(len(blocks), size=(9999, len(blocks)))
    null = np.bincount(region, weights=expected)[sample].sum(axis=1)
    print("Matched passes and picks", float(expected.sum()), PICKS)
    for o, outcome in enumerate(outcomes):
        for model, label in enumerate(("singles", "pairs", "random")):
            hits = np.zeros_like(size)
            for j, part in enumerate(parts):
                if label == "random":
                    selected = part[:quota[j]]
                else:
                    rank = scores[int(odd[j])][o, model, index[part]]
                    selected = part[np.argsort(-rank, kind="stable")[:quota[j]]]
                hits[j] = outcome[selected].sum()
            actual = np.bincount(region, weights=hits)[sample].sum(axis=1)
            ci = np.quantile(100*(actual/null-1), [.025, .975])
            lifts = [100*(hits[m].sum()/expected[m].sum()-1) for m in (odd, ~odd)]
            print(("real", "shuffle")[o], label, "passes, excess, odd/even/total %, interval, recall %, replicate",
                  hits.sum(), round(float(hits.sum()-expected.sum()), 2),
                  *(round(float(x), 6) for x in (*lifts, 100*(hits.sum()/expected.sum()-1),
                                                *ci, 100*hits.sum()/H)),
                  bool(min(lifts) >= 1 and ci[0] > 0))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable the regression checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path, help="Published sorted 40-bit survivors")
    main(parser.parse_args().live)
