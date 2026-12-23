"""Rank fresh affine-grid survivors using only local binary screening masks."""
from math import comb, gcd, prod
from random import Random
from time import process_time

import numpy as np
from flint import ctx, fmpz
from gmpy2 import powmod

from grid_order_new_theta36_screenyield import linked
from grid_strip_holdout import small_primes


GRIDS = 512
ROWS, WIDTH, DOMAIN = 16, 64, 1 << 14
RADIUS = 4
CAP = 7
TARGET = 1 << 126
PRIMES = tuple(small_primes(127))
WHEEL = prod(PRIMES)
TABLES = {p: (np.arange(WIDTH)[None, :]-np.arange(p)[:, None]) % p != 0 for p in PRIMES}


def geometry(masks):
    """Only mask pixels, with the sampled row in the middle of each strip."""
    r = RADIUS
    center = masks[:, r, :]
    row, col = np.nonzero(center)
    padded = np.pad(masks, ((0, 0), (0, 0), (r, r)))
    windows = np.lib.stride_tricks.sliding_window_view(padded, 2*r+1, axis=2)
    patches = windows[row, :, col, :]
    assert np.all(patches[:, r, r])
    patches[:, r, r] = False
    features = [center.sum(axis=1)[row]-1, center.sum(axis=0)[col]-1]
    for radius in (1, 2, 4):
        span = slice(r-radius, r+radius+1)
        features.append(patches[:, span, span].sum(axis=(1, 2)))
    for dy, dx in ((0, 1), (1, 0), (1, 1), (1, -1)):
        for distance in range(1, r+1):
            y, x = dy*distance, dx*distance
            a = patches[:, r-y, r-x]
            b = patches[:, r+y, r+x]
            features.extend((a | b, a & b))
            if distance <= 2:
                first = patches[:, :2*r+1-y, max(0, -x):2*r+1-max(0, x)]
                other = patches[:, y:, max(0, x):2*r+1-max(0, -x)]
                features.append((first & other).sum(axis=(1, 2)))
    return np.column_stack(features).astype(float)


def grid(seed, seen, steps):
    rng = Random(seed)
    while True:
        q = rng.randrange((1 << 43)+1, 1 << 44, 2)
        if fmpz(q).is_prime():
            break
    assert q not in steps and 3*TARGET < q**3
    steps.add(q)
    d = (TARGET+q-1)//q
    start = d+rng.randrange(d)
    slope = rng.randint(1, d >> 48)
    sampled = sorted({rng.randrange(DOMAIN) for _ in range(ROWS)})
    indices = np.array(sampled)[:, None]+np.arange(-RADIUS, RADIUS+1)
    masks = np.ones((*indices.shape, WIDTH), dtype=bool)
    for p in PRIMES:
        first = ((-pow(q, -1, p)-start) % p - (slope % p)*indices) % p
        masks &= TABLES[p][first]
    masks[(indices < 0) | (indices >= DOMAIN)] = False
    features = geometry(masks)

    # Independent direct checks of all central mask pixels and each survivor's status.
    truth = []
    for t, row in zip(sampled, masks[:, RADIUS, :], strict=True):
        initial = 1+q*(start+t*slope)
        for i, keep in enumerate(row):
            n = initial+q*i
            assert TARGET < n < 2*TARGET and keep == (gcd(n, WHEEL) == 1)
            if not keep:
                continue
            assert n not in seen
            seen.add(n)
            prime = bool(fmpz(n).is_prime())
            if prime:
                assert linked(n, q, 2) or linked(n, q, 3)
            else:
                assert powmod(2, (n-1)//2, n) != (-1 if n % 8 in (3, 5) else 1) % n
            truth.append(prime)
    assert len(features) == len(truth)
    return features, np.array(truth), len(sampled)*WIDTH


def fit(grids):
    """Logistic regression on standardized training features with a ridge penalty."""
    data = np.vstack([x for x, y, count in grids])
    target = np.concatenate([y for x, y, count in grids])
    print("Training feature rank, all-zero columns",
          np.linalg.matrix_rank(data), int((~data.any(axis=0)).sum()))
    scale = data.std(axis=0)
    scale[scale == 0] = 1
    design = np.column_stack((np.ones(len(data)), (data-data.mean(axis=0))/scale))
    penalty = np.eye(design.shape[1])*(0.001*len(data))
    penalty[0, 0] = 0
    coeff = np.zeros(design.shape[1])
    for _ in range(8):
        prob = 1/(1+np.exp(-design@coeff))
        gradient = design.T@(prob-target)+penalty@coeff
        hessian = design.T@((prob*(1-prob))[:, None]*design)+penalty
        change = np.linalg.solve(hessian, gradient)
        coeff -= change
    assert np.max(abs(change)) < 1e-8
    # Centering and intercept are common to all positions in a given ranking.
    return coeff[1:]/scale


def evaluate(grids, weights, tie_seed):
    rng = np.random.default_rng(tie_seed)
    distribution = np.ones(1)
    scores = []
    guaranteed = possible = 0
    for x, truth, count in grids:
        s, h = len(truth), int(truth.sum())
        assert s >= CAP
        values = x@weights
        order = np.lexsort((rng.random(s), -values))
        # Check every possible tie ordering at the last available test.
        cutoff = values[order[CAP-1]]
        guaranteed += int(truth[values > cutoff].any() or ((values >= cutoff) & ~truth).sum() < CAP)
        possible += int(truth[values >= cutoff].any())
        ranks = np.flatnonzero(truth[order])+1
        first = int(ranks[0]) if h else s
        success = int(first <= CAP and h > 0)
        probability = 1-comb(s-h, CAP)/comb(s, CAP)
        distribution = np.convolve(distribution, [1-probability, probability])
        random_cost = (s+1)/(h+1) if h else s
        wins = h*s-int(ranks.sum())-h*(h-1)//2
        scores.append([success, probability, first, random_cost, wins, h*(s-h)])
    observed, expected, cost, baseline, wins, pairs = np.sum(scores, axis=0)
    assert abs(distribution.sum()-1) < 1e-10
    assert guaranteed <= observed <= possible
    print("Minimum and maximum wins over all score ties", guaranteed, possible)
    print("Raw distinct, survivors, primes", sum(c for x,y,c in grids),
          sum(len(y) for x,y,c in grids), sum(int(y.sum()) for x,y,c in grids))
    print("Cap wins, random mean, random >= observed", int(observed), expected,
          distribution[int(observed):].sum())
    print("Mean ranked cost, random cost, within-grid pair accuracy",
          cost/len(grids), baseline/len(grids), wins/pairs)
    return np.array(scores)


def bootstrap(scores):
    """Resample whole held-out grids, preserving within-grid dependence."""
    rng = np.random.default_rng(72_101)
    draws = []
    for _ in range(32):
        resample = rng.integers(len(scores), size=(128, len(scores)))
        wins, mean, cost, baseline, pairs, total = scores[resample].sum(axis=1).T
        draws.append(np.column_stack(((wins-mean)/len(scores), cost/baseline, pairs/total)))
    print("95% intervals: probability difference, relative cost, pair accuracy")
    print(np.quantile(np.vstack(draws), [0.025, 0.975], axis=0))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start_time = process_time()
    seen, steps = set(), set()
    training = [grid(100_000+i, seen, steps) for i in range(GRIDS)]
    weights = fit(training)
    print("Training grids, features", GRIDS, len(weights))
    evaluate(training, weights, 70_503)
    del training
    holdout = [grid(200_000+i, seen, steps) for i in range(GRIDS)]
    print("Held-out grids", GRIDS)
    bootstrap(evaluate(holdout, weights, 70_504))
    print("CPU seconds", round(process_time()-start_time, 3))
