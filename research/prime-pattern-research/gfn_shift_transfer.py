"""Test carry-over of excess strikes on eight neighboring dyadic shifts."""

from collections import defaultdict
from contextlib import redirect_stdout
from decimal import localcontext
from fractions import Fraction
from hashlib import sha256
from math import sqrt
from random import Random
from time import process_time

import gmpy2 as mp
import numpy as np

import gfn_doubled_order as grid
import gfn_survival_product as units
from structure import primes_through, progression_primes


SCALE = 1 << 24
REPS = 2047
OFFSETS = (-4, -3, -2, -1, 1, 2, 3, 4)


def digest(products):
    return sha256(products.astype("<u4").tobytes()).hexdigest()


def private_axes():
    # Each vertex owns one odd prime not used by any other retained vertex.
    owners = {}
    for side, axes in enumerate((grid.LEFT, grid.RIGHT)):
        center = axes[0]+axes[-1]
        for value in axes:
            for p in grid.factors(value):
                if p > 261:
                    assert p*p > grid.LEFT[-1]
                    key = (Fraction(abs(2*value-center), center), value, side)
                    owners[p] = min(owners.get(p, key), key)
    xs, ys = (sorted(v for _, v, side in owners.values() if side == i) for i in (0, 1))
    assert (len(xs), len(ys)) == (1581, 1164)
    products = np.multiply.outer(np.asarray(xs, dtype=np.uint64), ys)
    assert np.count_nonzero((products >= grid.LOW) & (products <= grid.HIGH)) == 1474295
    return tuple(sorted(v for p, (_, v, side) in owners.items()
                        if side == i and p % 11 != 1) for i in (0, 1))


def prior_samples():
    with redirect_stdout(None):
        values, _, bins, _, _, _ = units.price_inputs()
    first = Random(20261221471).sample(range(len(values)), 4096)
    size = len(values)//2
    end = np.bincount(bins).cumsum().searchsorted(size)
    eligible = bins < end
    eligible[np.flatnonzero(bins == end)[:size-np.count_nonzero(eligible)]] = True
    eligible[first] = False
    frame = values[eligible]
    second = frame[Random(20261221479).sample(range(len(frame)), 4096)]
    assert sha256(second.astype("<u8").tobytes()).hexdigest() == (
        "d694a7b44261827be1440b9db98deb6a1ff8ae4c909b55c09ea8f0997ac6bc4c")
    return np.unique(np.concatenate((values[first], second, values[::len(values)//256][:256])))


def join(xs, ys, s, length, q):
    """A bucket match is a direct strike. No cross product of large residues is needed."""
    right = defaultdict(list)
    for j, y in enumerate(ys):
        right[-pow(y, -length, q) % q].append(j)
    left = [pow(x << s, length, q) for x in xs]
    return left, right


def matches(left, right, scale, q):
    rows = []
    cols = []
    for i, value in enumerate(left):
        hits = right.get((value*scale) % q)
        if hits:
            rows.extend([i]*len(hits))
            cols.extend(hits)
    return np.asarray(rows, dtype=np.int32), np.asarray(cols, dtype=np.int32)


def compatible(xs, ys, q, k):
    # q = 1 mod 8 in all three grids, so multiplication by two preserves the sign.
    assert q % 8 == 1
    x = np.array([mp.jacobi(v, q) for v in xs], dtype=np.int8)
    y = np.array([mp.jacobi(v, q) for v in ys], dtype=np.int8)
    assert np.all(x) and np.all(y)
    return x[:, None] == (1-2*(k % 2))*y


def score_grid(xs, ys, s, length, qs):
    live = np.ones((len(xs), len(ys)), dtype=bool)
    scores = np.zeros(live.shape, dtype=np.int64)
    common = ranking = 0.
    for q in qs:
        start = process_time()
        left, right = join(xs, ys, s, length, q)
        live[matches(left, right, 1, q)] = False
        common += process_time()-start
        start = process_time()
        k = (q-1)//(2*length)
        root = pow(2, length, q)
        shifts = {pow(root, h, q) for h in OFFSETS}-{1}
        assert len(shifts) <= k-1
        for multiplier in shifts:
            scores[matches(left, right, multiplier, q)] += SCALE
        if shifts:
            expected = round(Fraction(SCALE*len(shifts), k-1))
            scores -= expected*compatible(xs, ys, q, k)
        ranking += process_time()-start
    return live, scores, common, ranking


def check_probes(ds, s, length, qs, scores):
    for raw, recorded in zip(ds, scores, strict=True):
        d = int(raw)
        score = 0
        for q in qs:
            k = (q-1)//(2*length)
            actual = pow(d << s, length, q)
            assert actual != q-1
            alternatives = {pow(d << (s+h), length, q) for h in OFFSETS}-{actual}
            score += SCALE*((q-1) in alternatives)
            if alternatives and pow(actual, k, q) == pow(q-1, k, q):
                score -= round(Fraction(SCALE*len(alternatives), k-1))
        assert score == recorded


def select(live, scores, ties, rng):
    quotas = live.sum(axis=1)//4
    arms = {key: np.zeros_like(live) for key in ("shift", "random", "permuted", "small")}
    for row, quota in enumerate(quotas):
        columns = np.flatnonzero(live[row])
        permuted = rng.permutation(columns)
        order = ties[row, columns]
        for name, source in (("shift", columns), ("permuted", permuted)):
            ranked = np.lexsort((order, scores[row, source]))
            arms[name][row, columns[ranked[:quota]]] = True
        arms["random"][row, columns[order.argsort()[:quota]]] = True
        arms["small"][row, columns[:quota]] = True
    return arms, quotas


def later_screen(xs, ys, s, length, qs, live, ds):
    marks = np.zeros(live.shape, dtype=np.uint8)
    probabilities = np.ones(live.shape)
    cost = 0.
    for index, q in enumerate(qs, 1):
        start = process_time()
        left, right = join(xs, ys, s, length, q)
        r, c = matches(left, right, 1, q)
        new = live[r, c] & (marks[r, c] == 0)
        marks[r[new], c[new]] = index
        if index <= 24:
            cost += process_time()-start
        k = (q-1)//(2*length)
        allowed = compatible(xs, ys, q, k)
        assert allowed[r, c].all()
        probabilities[allowed] *= (k-1)/k
        for value in ds[r[new], c[new]]:
            assert pow(int(value) << s, length, q) == q-1
    return marks, probabilities, cost


def small_labels(ds, s, length, live):
    labels = np.zeros(live.shape, dtype=bool)
    costs = np.zeros(live.shape, dtype=np.int64)
    for row, col in zip(*np.nonzero(live), strict=True):
        d = int(ds[row, col])
        assert d < 1 << s and d % 3
        start = process_time()
        m = (d << s)**length
        assert m % 12 == 4
        if mp.powmod(3, m//2, m+1) == m:
            assert pow(3, m//2, m+1) == m
            labels[row, col] = True
        costs[row, col] = round((process_time()-start)*1e9)
    return labels, costs/1e9


def diagnostics(arms, live, labels, rng):
    chosen = arms["shift"]
    base = live.sum(axis=1)
    quota = chosen.sum(axis=1)
    positive = labels.sum(axis=1)
    actual = (labels & chosen).sum(axis=1)
    expectation = quota*positive/base
    expected = expectation.sum()
    lift = actual.sum()/expected
    shuffles = rng.hypergeometric(positive, base-positive, quota, size=(REPS, len(base))).sum(axis=1)
    p = (1+np.count_nonzero(shuffles >= actual.sum()))/(1+REPS)
    rows = rng.integers(0, len(base), size=(REPS, len(base)))
    boot = actual[rows].sum(axis=1)/expectation[rows].sum(axis=1)
    low, high = np.quantile(boot, [.025, .975])
    # Delete each y while keeping the existing slate and its new within-row quota.
    leave = ((quota[:, None]-chosen)*(positive[:, None]-labels)/(base[:, None]-live)).sum(axis=0)
    ratios = (actual.sum()-(chosen & labels).sum(axis=0))/leave
    hits = {key: int((labels & selected).sum()) for key, selected in arms.items()}
    print("Eligible, slots, positive, hits", int(base.sum()), int(quota.sum()), int(positive.sum()), hits)
    print("Expected, lift, interval, shuffle p, y-delete range", round(expected, 5),
          *(round(float(v), 7) for v in (lift, low, high, p, ratios.min(), ratios.max())))
    print("Recall and misses", round(actual.sum()/positive.sum(), 7), int(positive.sum()-actual.sum()))
    return hits, lift, p, low, ratios.min()


def experiment(xs, ys, s, j, moduli, excluded=None):
    length = 1 << j
    physical = j == 23
    initial, future = moduli[:24], moduli[24:88]
    assert len(initial) == 24 and len(future) == 64
    ds = np.multiply.outer(np.asarray(xs, dtype=np.uint32), np.asarray(ys, dtype=np.uint32))
    assert max(xs)*max(ys) < 1 << 32
    rng = np.random.default_rng(20261221490+j)
    ties = rng.random(ds.shape)
    live, scores, common, scoring = score_grid(xs, ys, s, length, initial)
    if physical:
        live &= (ds >= grid.LOW) & (ds <= grid.HIGH)
        live &= ~np.isin(ds, excluded, kind="sort")
        live[:, ys.index(52201)] = False
        assert digest(ds[live]) == "b1f9b03cfe89e3870329115f2ea63feed81397cd2045fac1c29be01765237cfd"
        assert sha256(scores[live].astype("<i4").tobytes()).hexdigest() == (
            "c46082bd1204d3470ec708b817bd6c1a8edfbe82f74971c0af1c0524d5045fad")
    assert live.sum(axis=1).min() >= 4
    check_probes(ds[live][:32], s, length, initial, scores[live][:32])
    start = process_time()
    arms, quotas = select(live, scores, ties, rng)
    sorting = process_time()-start
    print("Grid, axes, cutoff primes, selected digest", (s, j), ds.shape,
          (initial[-1], future[23], future[-1]), digest(ds[arms["shift"]]))
    marks, probs, extra = later_screen(xs, ys, s, length, future, live, ds)
    deeper = live & ((marks == 0) | (marks > 24))
    arms["deep"] = np.zeros_like(live)
    for row, quota in enumerate(quotas):
        cols = np.flatnonzero(deeper[row])
        arms["deep"][row, cols[ties[row, cols].argsort()[:quota]]] = True
    print("Common, scoring, selection, deeper CPU seconds",
          *(round(t, 6) for t in (common, scoring, sorting, extra)))
    print("Deeper live and first-index digest", int(deeper.sum()), sha256(marks[live].tobytes()).hexdigest())
    if physical:
        labels = live & (marks == 0)
    else:
        labels, costs = small_labels(ds, s, length, live)
        assert not np.any(labels & (marks > 0))
        print("Label digest, selected, discarded, full power and replay times",
              digest(ds[labels]), round(costs[arms["shift"]].sum(), 6),
              round(costs[live & ~arms["shift"]].sum(), 6), round(costs.sum(), 6))
    hits, lift, p, low, worst = diagnostics(arms, live, labels, rng)
    if not physical:
        passed = lift >= 1.1 and p < .025 and low > 1 and hits["shift"] >= hits["deep"]
    else:
        weights = (arms["shift"]-quotas[:, None]/live.sum(axis=1)[:, None])*live
        contrast = np.sum(weights*(labels-probs))
        sigma = sqrt(np.sum(weights**2*probs*(1-probs)))
        print("Centered contrast, sigma, z", contrast, sigma, contrast/sigma)
        passed = contrast > 6*sigma and lift >= 1.005 and worst > 1 and hits["shift"] > hits["permuted"]
    print("Pass", bool(passed))


def run():
    axes = [p for p in primes_through(22000) if p > 15000][:512]
    assert len(axes) == 512
    for j, s, offset in ((2, 30, 0), (3, 31, 256)):
        qs = [p for p in primes_through(15000) if (p-1) % (2 << j) == 0]
        experiment(axes[offset:offset+128], axes[offset+128:offset+256], s, j, qs)
    excluded = prior_samples()
    xs, ys = private_axes()
    primes = progression_primes(2*grid.L, 1 << 40)
    experiment(xs, ys, grid.SHIFT, 23, primes, excluded)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with localcontext() as context:
        context.prec = 55
        run()
