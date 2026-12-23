"""Frozen band-overlap ranking experiment on disjoint signed quartics."""

from collections import Counter
from dataclasses import dataclass
from hashlib import sha256
from math import comb, exp, log1p
from sys import argv
from time import process_time

import numpy as np
from flint import fmpz

from prime_norm_window_wheel_quartictransfer import primorial, q, quartic


SEED = 20261220717
LIMITS = (1, 31, 251, 4096, 1 << 17, 1 << 19)
ARMS = (
    ("train", range(64, 192), [range(900, 1380)]),
    ("primary", range(192, 288), [range(-839, -359)]),
    ("replica", range(288, 384), [range(-239, -65), range(66, 240)]),
)
DIRECTIONS = ((0, 1), (1, 0), (1, 1), (1, -1))
CLOCK = Counter()


@dataclass
class Pool:
    name: str
    values: list
    groups: list
    quotas: list
    features: np.ndarray
    density: np.ndarray
    planted: np.ndarray


def budget(count):
    return count * 263602 // 2328340


def grid_features(masks, rows, columns):
    """Look up only masked flags. No wraparound at strip edges."""
    features = []
    density = np.zeros(len(rows), dtype=int)
    for depth, mask in enumerate(masks):
        padded = np.pad(mask, 8)

        def at(dr, dc):
            return padded[rows + 8 + dr, columns + 8 + dc]

        for dr, dc in DIRECTIONS:
            forward = [at(dr*i, dc*i) for i in range(1, 9)]
            backward = [at(-dr*i, -dc*i) for i in range(1, 9)]
            for radius in (2, 4, 8):
                count = sum(forward[:radius]) + sum(backward[:radius])
                pairs = sum(forward[i] * backward[i] for i in range(radius))
                features.extend((count, pairs))
                if depth == len(masks)-1:
                    if radius == 8:
                        density += count
                    if (dr, dc, radius) == (0, 1, 2):
                        planted = pairs > 0
            for ray in (forward, backward):
                end = np.ones(len(rows), dtype=np.uint8)
                features.append(1 + np.argmax(ray + [end], axis=0))
            for offset in (-2, -1, 1, 2):
                coincidences = np.zeros(len(rows), dtype=np.uint8)
                for i in range(-4, 5):
                    if i:
                        other = at(dr*i - dc*offset, dc*i + dr*offset)
                        coincidences += at(dr*i, dc*i) * other
                features.append(coincidences)
    return np.column_stack(features).astype(np.uint8), density, planted


def generate(arm, stages):
    name, exponents, strips = ARMS[arm]
    rng = np.random.default_rng(SEED + arm)
    columns = [[v for v in strip if v % 3] for strip in strips]
    masks = [np.zeros((len(stages), len(exponents), len(strip)), dtype=np.uint8)
             for strip in columns]
    sampled = []
    shortages = 0
    values, groups, quotas = [], [], []
    coordinates = [[] for strip in strips]
    prior = []
    start = process_time()
    for row, a in enumerate(exponents):
        survivors = []
        x = (-2)**a
        for band, strip in enumerate(columns):
            for col, v in enumerate(strip):
                n = quartic(v, x)
                assert n % 24 == 17 and (n-1) % (x*x) == 0
                number = fmpz(n)
                for level, stage in enumerate(stages):
                    if number.gcd(stage) != 1:
                        break
                    masks[band][level, row, col] = 1
                else:
                    survivors.append((band, col, n))
        rng.shuffle(survivors)
        hazard = -log1p(-17 * exp(np.euler_gamma) / (4*a+1))
        size = round(.7799922132 / hazard)
        if arm:
            shortages += len(survivors) < size
            survivors = survivors[:size]
        prior.append(len(survivors) * hazard)
        first = len(values)
        for band, col, n in survivors:
            coordinates[band].append((len(values), row, col))
            values.append(n)
            sampled.append((a, columns[band][col]))
        groups.append(slice(first, len(values)))
        quotas.append(budget(len(values)) - budget(first))
    assert len(values) == len(set(values)) and min(quotas) > 0
    CLOCK[name+" common"] = process_time()-start
    print(name, "raw", sum(map(len, columns))*len(exponents),
          "survivors", sum(m.sum(axis=(1, 2)) for m in masks),
          "used", len(values), "short", shortages,
          "prior mean", round(float(np.mean(prior)), 6), "budget", sum(quotas))

    print(name, "sample", sha256(np.asarray(sampled, dtype="<i4").tobytes()).hexdigest())
    start = process_time()
    parts = []
    for mask, coords in zip(masks, coordinates, strict=True):
        ids, rows, cols = np.array(coords).T
        parts.append((ids, *grid_features(mask, rows, cols)))
    ids, matrices, counts, flags = zip(*parts)
    order = np.argsort(np.concatenate(ids))
    pool = Pool(name, values, groups, quotas, np.vstack(matrices)[order],
                np.concatenate(counts)[order], np.concatenate(flags)[order])
    assert pool.features.shape == (len(values), 192)
    CLOCK[name+" grid"] = process_time()-start
    return pool


def label(pool):
    positive = np.zeros(len(pool.values), dtype=bool)
    tests = np.zeros(len(pool.values))
    replay = np.zeros_like(tests)
    for i, n in enumerate(pool.values):
        start = process_time()
        positive[i] = pow(fmpz(3), (n-1)//2, fmpz(n)) == n-1
        tests[i] = process_time()-start
        if positive[i]:
            start = process_time()
            assert pow(6, (n-1)//2, n) == n-1
            replay[i] = process_time()-start
    CLOCK[pool.name+" base3"] = tests.sum()
    CLOCK[pool.name+" base6"] = replay.sum()
    print(pool.name, "positives", positive.sum())
    return positive, tests, replay


def tree_step(features, residual, outputs, train, apply, depth, bins):
    """Split by maximum reduction of the residual sum of squares."""
    if depth == 2 or len(train) < 96:
        outputs[apply] += .15 * residual[train].mean()
        return
    target = residual[train]
    hist = np.ascontiguousarray(bins[:, train])
    size = features.shape[1] * 17
    counts = np.bincount(hist.ravel(), minlength=size).reshape(-1, 17).cumsum(axis=1)
    weights = np.broadcast_to(target, hist.shape)
    totals = np.bincount(hist.ravel(), weights.ravel(), minlength=size)
    left = totals.reshape(-1, 17).cumsum(axis=1)
    valid = (counts >= 48) & (counts <= len(train)-48)
    if not valid.any():
        outputs[apply] += .15 * target.mean()
        return
    merit = np.full(counts.shape, -np.inf)
    n, y = counts[valid], left[valid]
    merit[valid] = y*y/n + (target.sum()-y)**2/(len(train)-n)
    col, threshold = np.unravel_index(merit.argmax(), merit.shape)
    split = features[:, col] <= threshold
    for direction in (True, False):
        subtrain = train[split[train] == direction]
        subapply = apply[split[apply] == direction]
        tree_step(features, residual, outputs, subtrain, subapply, depth+1, bins)


def fit(pools, flags, shuffled=False):
    train = pools[0]
    rng = np.random.default_rng(SEED + 3)
    target = flags.astype(float)
    for group in train.groups:
        target[group] -= target[group].mean()
        if shuffled:
            rng.shuffle(target[group])
    features = np.vstack([p.features for p in pools])
    assert features.max() <= 16
    n = len(target)
    bins = features[:n].T + 17*np.arange(features.shape[1])[:, None]
    prediction = np.zeros(len(features))
    for _ in range(32):
        tree_step(features, target - prediction[:n], prediction,
                  np.arange(n), np.arange(len(features)), 0, bins)
    return np.split(prediction, np.cumsum([len(p.values) for p in pools[:-1]]))


def pick(pool, score):
    chosen = np.zeros(len(score), dtype=bool)
    for group, quota in zip(pool.groups, pool.quotas, strict=True):
        order = np.argsort(-score[group], kind="stable")
        chosen[group.start + order[:quota]] = True
    assert chosen.sum() == budget(len(pool.values))
    return chosen


def rankings(pools, training, deep):
    scores = {}
    for name, flags in (("grid", training), ("shuffle", training), ("planted", pools[0].planted)):
        start = process_time()
        scores[name] = fit(pools, flags, name == "shuffle")
        CLOCK["fit "+name] = process_time()-start
    picks = []
    for arm, pool in enumerate(pools[1:], 1):
        start = process_time()
        extra = np.array([int(fmpz(n).gcd(deep) == 1) for n in pool.values])
        CLOCK[pool.name+" deeper"] = process_time()-start
        options = {"uniform": np.zeros(len(extra)), "deeper": extra, "density": pool.density,
                   "shuffle": scores["shuffle"][arm], "grid": scores["grid"][arm]}
        choices = {}
        for name, score in options.items():
            start = process_time()
            choices[name] = pick(pool, score)
            CLOCK[pool.name+" pick "+name] = process_time()-start
        picks.append((choices, extra))
        mask = np.packbits(choices["grid"]).tobytes()
        print(pool.name, "frozen grid", sha256(mask).hexdigest())
        if "--masks" in argv:
            print(pool.name, "selected bitset", mask.hex())
        planted = pick(pool, scores["planted"][arm])
        oracle = pick(pool, pool.planted.astype(int))
        assert pool.planted[planted].sum() == pool.planted[oracle].sum()
        print(pool.name, "extra strikes", sum(extra == 0),
              "planted hits", pool.planted[planted].sum(),
              "vs uniform", pool.planted[choices["uniform"]].sum(),
              "grid index sum", np.flatnonzero(choices["grid"]).sum())
    return picks

def block_interval(numerators, denominators, draws):
    numerators = numerators.reshape(-1, 8).sum(axis=1)[draws].sum(axis=1)
    denominators = denominators.reshape(-1, 8).sum(axis=1)[draws].sum(axis=1)
    valid = denominators > 0
    return np.round(np.quantile(numerators[valid]/denominators[valid], [.025, .975]), 4).tolist()


def assess(pool, rankings, seed):
    picks, extra = rankings
    flags, tests, replay = label(pool)
    assert extra[flags].all()
    per_group = np.array([flags[g].sum() for g in pool.groups])
    positive = per_group > 0
    expected_primes, expected_hits = [], []
    mass = np.array([1.])
    for g, quota, k in zip(pool.groups, pool.quotas, per_group, strict=True):
        size = g.stop - g.start
        expected_primes.append(k * quota / size)
        chance = 1 - comb(size-k, quota) / comb(size, quota)
        mass = np.convolve(mass, [1-chance, chance])
        expected_hits.append(chance)
    expected_primes = np.array(expected_primes)
    print(pool.name, "positive pools", positive.sum(), "expected uniform pools, primes",
          round(sum(expected_hits), 6), round(expected_primes.sum(), 6))
    blocks = len(pool.groups)//8
    draws = np.random.default_rng(seed).integers(blocks, size=(4096, blocks))
    for name, mask in picks.items():
        chosen = flags & mask
        counts = np.array([chosen[g].sum() for g in pool.groups])
        hits = counts > 0
        print(name, "pools", hits.sum(), "primes", counts.sum(),
              "recall", round(counts.sum()/flags.sum(), 5),
              "yield lift", round(counts.sum()/expected_primes.sum(), 5),
              "selected test/replay", round(tests[mask].sum(), 6), round(replay[mask].sum(), 6))
        if name == "grid":
            print("grid retention", round(hits.sum()/positive.sum(), 6),
                  "random upper tail", round(mass[hits.sum():].sum(), 8),
                  "block CIs retention", block_interval(hits, positive, draws),
                  "recall", block_interval(counts, per_group, draws),
                  "lift", block_interval(counts, expected_primes, draws))
        CLOCK[name+" selected"] += tests[mask].sum() + replay[mask].sum()
        CLOCK[name+" hits"] += int(hits.sum())


def main():
    start = process_time()
    primes = q.primes_to(LIMITS[-1])
    CLOCK["primes"] = process_time()-start
    stages = []
    for lo, hi in zip(LIMITS, LIMITS[1:]):
        start = process_time()
        stages.append(primorial(p for p in primes if lo < p <= hi))
        CLOCK["products" if hi <= 1 << 17 else "deep product"] += process_time()-start
    pools = [generate(i, stages[:-1]) for i in range(len(ARMS))]
    training, _, _ = label(pools[0])
    frozen = rankings(pools, training, stages[-1])
    if "--evaluate" in argv:
        for i, (pool, choices) in enumerate(zip(pools[1:], frozen, strict=True)):
            assess(pool, choices, SEED+4+i)
        shared = CLOCK["primes"] + CLOCK["products"]
        shared += sum(CLOCK[p.name+" common"] for p in pools[1:])
        grid = CLOCK["train common"] + CLOCK["train base3"] + CLOCK["train base6"]
        grid += CLOCK["fit grid"] + sum(CLOCK[p.name+" grid"] for p in pools)
        deep = CLOCK["deep product"] + sum(CLOCK[p.name+" deeper"] for p in pools[1:])
        for name, overhead in (("uniform", 0), ("grid", grid), ("deeper", deep)):
            picking = sum(CLOCK[p.name+" pick "+name] for p in pools[1:])
            total = shared + overhead + picking + CLOCK[name+" selected"]
            print(name, "CPU with setup", round(total, 6),
                  "pools per CPU second", round(CLOCK[name+" hits"]/total, 4))
    print("CPU", {key: round(float(v), 6) for key, v in CLOCK.items()})


if __name__ == "__main__":
    main()
