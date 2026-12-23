"""Test a learned bottom-eighth ranking on held-out generalized Fermat grids."""

from dataclasses import dataclass
from hashlib import sha256
from math import prod
from time import process_time as clock

import gmpy2 as mp
import numpy as np

import gfn_core_rank as core
import gfn_shift_four as four
from gfn_sign_ranking import screen
from gfn_symmetric_grid import digest
from prime_norm_window_wheel_quarticgridpredict import grid_features, tree_step
from structure import primes_through


SLICES = (slice(0, 320), slice(320, 832), slice(832, 1344))
SEED = 20261222600


@dataclass
class Panel:
    j: int
    components: tuple
    values: np.ndarray
    pairs: np.ndarray
    masks: tuple
    groups: np.ndarray
    sizes: np.ndarray
    deeper: np.ndarray
    fees: dict


def portions(lo, hi):
    values, codes = four.axis(lo, hi)
    assert all(prod(row) == x and set(row) <= core.REPLAY_PRIMES
               for x, row in zip(values, codes, strict=True))
    ordered = sorted(range(len(values)), key=lambda i: sha256(f"tail-grid-{values[i]}".encode()).digest())
    parts = []
    for indices in SLICES:
        take = sorted(ordered[indices])
        parts.append((np.asarray(values, dtype="<u8")[take], [codes[i] for i in take]))
    return parts


def populations():
    left = portions(237377, 247389)
    right = portions(219468, 228725)
    raw = [np.multiply.outer(x, y).ravel() for (x, _), (y, _) in zip(left, right, strict=True)]
    ds, first, counts = np.unique(np.concatenate(raw), return_index=True, return_counts=True)
    # All products lie in an interval of ratio below two. Distinct products
    # therefore have distinct odd parts.
    assert int(ds[-1]) < 2*int(ds[0])
    odd = ds >> np.bitwise_count((ds & -ds)-1)
    assert len(np.unique(odd)) == len(ds)
    primitive = np.fromiter((not mp.is_power(d) for d in odd.tolist()), dtype=bool, count=len(ds))
    usable = primitive & (counts == 1)
    print("Cells, distinct, repeated cells, singleton powers", counts.sum(), len(ds),
          counts[counts > 1].sum(), np.count_nonzero((counts == 1) & ~primitive))
    data = []
    start = 0
    for i, cells in enumerate(raw):
        mask = usable & (first >= start) & (first < start+len(cells))
        pairs = first[mask]-start
        assert np.array_equal(cells[pairs], ds[mask])
        data.append((ds[mask], pairs, (left[i][1], right[i][1])))
        start += len(cells)
    return data


def prepare(j, data, setup):
    start = clock()
    ds, pairs, components = data
    side = len(components[0])
    positions = [q for q in primes_through(4096) if (q-1) % (2 << j) == 0]
    first = screen(ds, 4, j, [q for q in positions if q < 512])
    live = first.copy()
    live[first] = screen(ds[first], 4, j, [q for q in positions if 512 <= q < 2048])
    masks = []
    for keep in (first, live):
        matrix = np.zeros((side, side), dtype=np.uint8)
        matrix.flat[pairs[keep]] = 1
        masks.append(matrix)
    values = ds[live]
    # The original height routine treats its argument as half the base.
    bands, _ = core.height_groups(values << 3, j, width=30)
    valuation = np.bitwise_count((values & -values)-1)
    assert valuation.max() <= 6
    _, groups, sizes = np.unique(7*bands+valuation, return_inverse=True, return_counts=True)
    fees = {"common": setup+clock()-start}
    start = clock()
    deeper = screen(values, 4, j, [q for q in positions if q >= 2048])
    fees["extra"] = clock()-start
    print("Power, eligible, at 512, 2048, 4096, groups, digest", 1 << j, len(ds), first.sum(),
          len(values), deeper.sum(), len(sizes), digest(values))
    return Panel(j, components, values, pairs[live], tuple(masks), groups, sizes, deeper, fees)


def features(panel, permute=False):
    start = clock()
    masks = panel.masks
    side = len(masks[0])
    rows, columns = divmod(panel.pairs, side)
    if permute:
        rng = np.random.default_rng(SEED+10+panel.j)
        x, y = rng.permutation(side), rng.permutation(side)
        masks = tuple(mask[np.ix_(x, y)] for mask in masks)
        rows, columns = np.argsort(x)[rows], np.argsort(y)[columns]
    # The gap calculation uses integer temporaries. Bound them by batching
    # the focal pixels while retaining the full surrounding image.
    matrix = np.empty((len(rows), 100), dtype=np.uint8)
    density = np.empty(len(rows), dtype=int)
    planted = np.empty(len(rows), dtype=bool)
    for start_row in range(0, len(rows), 8192):
        batch = slice(start_row, start_row+8192)
        matrix[batch, :96], density[batch], planted[batch] = grid_features(
            masks, rows[batch], columns[batch])
    for pos, mask in enumerate(masks):
        assert np.all(mask[rows, columns] == 1)
        matrix[:, 96+2*pos] = (mask.sum(axis=1)[rows]-1)//32
        matrix[:, 97+2*pos] = (mask.sum(axis=0)[columns]-1)//32
    assert matrix.max() <= 16
    panel.fees["permuted" if permute else "features"] = clock()-start
    return matrix, density, planted


def fit(matrix, groups, flags, shuffle=False):
    target = flags.astype(float)
    sizes = np.bincount(groups)
    target -= (np.bincount(groups, weights=target)/sizes)[groups]
    if shuffle:
        original = target.copy()
        rng = np.random.default_rng(SEED+20)
        for idx in np.split(np.argsort(groups, kind="stable"), sizes.cumsum()[:-1]):
            target[idx] = rng.permutation(target[idx])
        assert np.count_nonzero(target != original) > len(target)//20
    n = len(target)
    bins = matrix[:n].T+17*np.arange(matrix.shape[1], dtype=np.int32)[:, None]
    predictions = np.zeros(len(matrix))
    training, apply = np.arange(n), np.arange(len(matrix))
    for _ in range(8):
        tree_step(matrix, target-predictions[:n], predictions, training, apply, 0, bins)
    return predictions


def train(panels):
    training, *tests = panels
    start = clock()
    labels, _ = core.classify(training, 4)
    label_time = clock()-start
    print("Training prime count, label seconds", int(labels.sum()), label_time)
    base = [features(p) for p in panels]
    scrambled = [features(p, permute=True)[0] for p in tests]
    start = clock()
    matrix = np.vstack([a for a, _, _ in base]+scrambled)
    sizes = [len(p.values) for p in [*panels, *tests]]
    cuts = np.cumsum(sizes)[:-1]
    scores = np.split(fit(matrix, training.groups, labels), cuts)
    fit_time = clock()-start
    shuffled = np.split(fit(matrix, training.groups, labels, shuffle=True), cuts)
    planted = base[0][2]
    check = np.split(fit(matrix, training.groups, planted), cuts)
    midpoint = (check[0][planted].mean()+check[0][~planted].mean())/2
    timing = training.fees["common"]+training.fees["features"]+label_time+fit_time
    print("Fit seconds, total training charge", fit_time, timing)
    selections = []
    for i, panel in enumerate(tests, 1):
        accuracy = np.mean((check[i] > midpoint) == base[i][2])
        print("Planted accuracy", accuracy)
        assert accuracy >= .99
        arms = choose(panel, scores[i], shuffled[i], scores[i+2], base[i][1], timing)
        selections.append(arms)
    return selections


def choose(panel, score, shuffled, permuted, density, training):
    start = clock()
    tie = np.random.default_rng(SEED+panel.j).random(len(score))
    quota = panel.sizes-panel.sizes//8
    common = panel.fees["common"]+clock()-start
    features_fee = panel.fees["features"]
    arms = {}
    for name, prediction, extra in (
        ("model", score, training+features_fee),
        ("shuffled", shuffled, training+features_fee),
        ("permuted", permuted, training+panel.fees["permuted"]),
        ("density", density, features_fee),
        ("random", None, 0),
        ("deeper", None, panel.fees["extra"]),
    ):
        start = clock()
        keys = (tie, panel.groups) if prediction is None else (tie, -prediction, panel.groups)
        order = np.lexsort(keys)
        if name == "deeper":
            order = order[panel.deeper[order]]
        selected = core.select(order, panel.groups, quota)
        arms[name] = selected, common+extra+clock()-start
        if name != "deeper":
            assert np.array_equal(np.bincount(panel.groups[selected], minlength=len(quota)), quota)
    print("Frozen model selection", panel.j, digest(np.sort(panel.values[arms["model"][0]])))
    return arms


def evaluate(panel, arms):
    flags, costs = core.classify(panel, 4)
    positives = np.bincount(panel.groups[flags], minlength=len(panel.sizes))
    omissions = panel.sizes//8
    expected = positives*omissions/panel.sizes
    total = positives.sum()
    print("Power, actual primes, digest, expected random misses", 1 << panel.j, total,
          digest(panel.values[flags]), round(expected.sum(), 5))
    hits = {}
    for name, (selected, setup) in arms.items():
        hits[name] = np.bincount(panel.groups[selected[flags[selected]]], minlength=len(positives))
        found = hits[name].sum()
        test, replay = costs[selected].sum(axis=0)/1e9
        discarded = costs.sum()/1e9-test-replay
        print(name, "slots, hits, lost, recall, lift per job, occupied",
              len(selected), found, total-found, round(found/total, 7),
              round(found*len(flags)/(total*len(selected)), 7), np.count_nonzero(hits[name]))
        print("Setup, tests, replay, total and discarded label seconds",
              *(round(x, 5) for x in (setup, test, replay, setup+test+replay, discarded)))
    rng = np.random.default_rng(SEED+30+panel.j)
    shape = (core.REPS, len(positives))
    null = rng.hypergeometric(positives, panel.sizes-positives, omissions, size=shape).sum(axis=1)
    missed = positives-hits["model"]
    p = (1+np.count_nonzero(null <= missed.sum()))/(core.REPS+1)
    samples = rng.integers(0, len(positives), size=shape)
    ci = np.quantile(missed[samples].sum(axis=1)/expected[samples].sum(axis=1), [.025, .975])
    ratio = missed.sum()/expected.sum()
    passed = ratio <= .5 and p < .025 and ci[1] < 1 and hits["model"].sum() >= hits["deeper"].sum()
    print("Loss ratio, shuffle interval, p, bootstrap, pass", round(ratio, 8),
          np.quantile(null, [.025, .975]), p, ci, passed)
    return passed


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all panel, feature and proof checks")
    start = clock()
    data = populations()
    preparation = clock()-start
    panels = [prepare(j, panel, preparation) for j, panel in enumerate(data, 2)]
    arms = train(panels)
    gates = [evaluate(p, a) for p, a in zip(panels[1:], arms, strict=True)]
    print("Both grid tests passed", all(gates))
