"""Predict later factor hits by fixed graph diffusion on the actual Proth labels."""

import argparse
from hashlib import sha256
from math import sqrt
from statistics import NormalDist
from time import process_time

from flint import ctx
import numpy as np

from proth_eta import COUNT
from proth_eta_band31 import DIGEST as TRAIN_SHA, FILE as TRAIN_FILE
from proth_eta_erasure import trial_support


BLOCK = 1 << 18
GROUPS = (1 << 15, 1 << 15, 5 * 7 * 11 * 13, 17 * 19 * 23)
STEPS = 4
SEED = 20_261_217
NODES = 5_438_811
HEAT_SHA = "9b74a09304944603a25c82266fd6f0d93c5128e29f1bb0f37b744388a23793b1"
CONTROL_SHA = "070071e24b183c71eee391336eddb5fed3a752b40d318bdcae6713b55f5c95cf"


def chunks(size):
    for start in range(0, size, BLOCK):
        yield slice(start, min(start + BLOCK, size))


def trial_nodes():
    packed = np.frombuffer(trial_support(), dtype=np.uint8)
    labels = np.empty(NODES, dtype="<u4")
    offset = 0
    for piece in chunks(len(packed)):
        bits = np.unpackbits(packed[piece], bitorder="little")
        positions = np.flatnonzero(bits) + 8 * piece.start
        labels[offset:offset + len(positions)] = positions
        offset += len(positions)
    assert offset == NODES
    return labels


def training_indices(labels):
    raw = TRAIN_FILE.read_bytes()
    assert sha256(raw).hexdigest() == TRAIN_SHA
    rows = np.frombuffer(raw, dtype="<u4").reshape(-1, 2)
    assert np.all(rows[:, 1] > 2**30) and np.all(rows[:, 1] < 2**31)
    distinct = np.unique(rows[:, 0])
    indices = np.searchsorted(labels, distinct)
    assert len(indices) == 175_810 and np.array_equal(labels[indices], distinct)
    return indices


def groups(t):
    yield t >> 11
    yield t & ((1 << 15) - 1)
    yield t % GROUPS[2]
    yield t % GROUPS[3]


def diffuse(labels, seeds):
    """Apply (I+P)/2 four times, keeping the clique matrices implicit."""
    heat = np.zeros(len(labels), dtype="<f8")
    heat[seeds] = 1
    sizes = [np.zeros(n, dtype=np.int64) for n in GROUPS]
    for step in range(STEPS):
        means = [np.zeros(n) for n in GROUPS]
        for piece in chunks(len(labels)):
            for j, group in enumerate(groups(labels[piece])):
                if step == 0:
                    sizes[j] += np.bincount(group, minlength=GROUPS[j])
                means[j] += np.bincount(group, weights=heat[piece], minlength=GROUPS[j])
        for total, size in zip(means, sizes):
            np.divide(total, size, where=size != 0, out=total)
        # All means are frozen before the in-place update.
        for piece in chunks(len(labels)):
            current = heat[piece]
            current *= 0.5
            for j, group in enumerate(groups(labels[piece])):
                current += 0.125 * means[j][group]
        assert abs(heat.sum() - len(seeds)) < 1e-7
        assert 0 <= heat.min() <= heat.max() <= 1
    return heat


def dense_control():
    labels = np.array(sorted({i + d for i in range(12)
                              for d in (0, 2048, 32768, 5005, 7429)}), dtype="<u4")
    seeds = [1, 4, 14, 32, 49]
    expected = np.zeros(len(labels))
    expected[seeds] = 1
    walk = np.eye(len(labels)) / 2
    for code in (labels // 2048, labels % 32768, labels % 5005, labels % 7429):
        equal = code[:, None] == code[None, :]
        walk += equal / equal.sum(axis=1)[:, None] / 8
    for _ in range(STEPS):
        expected = (walk * expected[None, :]).sum(axis=1)
    assert np.max(np.abs(diffuse(labels, seeds) - expected)) < 1e-14
    print("Dense reference nodes", len(labels))


def planted_control():
    """Diagnostic only, with an artificial pattern on an independent toy list."""
    period = GROUPS[2]
    labels = np.arange(20 * period, dtype="<u4")
    trait = (labels % period) % 17 == 5
    train = np.flatnonzero(trait & (labels < 10 * period))
    heat = diffuse(labels, train)[10 * period:]
    later = trait[10 * period:]
    assert heat[later].min() > heat[~later].max()
    print("Artificial later labels, positives, AUC", len(later), later.sum(), 1)


def freeze():
    labels = trial_nodes()
    train = training_indices(labels)
    start = process_time()
    heat = diffuse(labels, train)
    print("Nodes, positive training labels, diffusion CPU seconds",
          len(labels), len(train), round(process_time() - start, 3))
    control = np.arange(len(labels), dtype="<u4")
    np.random.Generator(np.random.PCG64(SEED)).shuffle(control)
    heat.flags.writeable = False
    control.flags.writeable = False
    print("Scores SHA-256", sha256(heat).hexdigest())
    print("Control SHA-256", sha256(control).hexdigest(), flush=True)
    assert sha256(heat).hexdigest() == HEAT_SHA and sha256(control).hexdigest() == CONTROL_SHA
    return labels, train, heat, control


def holdout(labels, train):
    """Only access the post-training information after verifying both digests."""
    from proth_eta_band31 import LIVE, current_mask
    from proth_eta_band34 import DIGEST, FILE

    packed = np.frombuffer(current_mask(), dtype=np.uint8)
    eligible = np.zeros(len(labels), dtype=bool)
    for piece in chunks(len(labels)):
        t = labels[piece]
        eligible[piece] = (packed[t >> 3] >> (t & 7)) & 1
    assert eligible.sum() == LIVE and not eligible[train].any()
    raw = FILE.read_bytes()
    assert sha256(raw).hexdigest() == DIGEST
    codes = np.frombuffer(raw, dtype="<u8")
    assert np.all(codes >> 26 > 2**31) and np.all(codes >> 26 < 2**34)
    later = np.unique((codes % COUNT).astype("<u4"))
    indices = np.searchsorted(labels, later)
    assert np.array_equal(labels[indices], later)
    hit = np.zeros(len(labels), dtype=bool)
    hit[indices] = True
    assert not hit[train].any()
    hit &= eligible
    assert hit.sum() == 463_838
    print("Eligible, later archive rows, distinct later labels, eligible hits",
          LIVE, len(codes), len(later), hit.sum())
    return eligible, hit


def random_reference(n, hits, k):
    """Hypergeometric probabilities around the mode, omitting negligible tails."""
    lo, hi = max(0, hits + k - n), min(hits, k)
    mode = (k + 1) * (hits + 1) // (n + 2)
    lower = []
    weight = 1.0
    for j in range(mode, lo, -1):
        weight *= j * (n - hits - k + j) / ((hits - j + 1) * (k - j + 1))
        if weight < 1e-30:
            break
        lower.append(weight)
    upper = []
    weight = 1.0
    for j in range(mode, hi):
        weight *= (hits - j) * (k - j) / ((j + 1) * (n - hits - k + j + 1))
        if weight < 1e-30:
            break
        upper.append(weight)
    values = np.arange(mode - len(lower), mode + len(upper) + 1)
    mass = np.array(lower[::-1] + [1.0] + upper)
    mass /= mass.sum()
    mean = hits * k / n
    assert abs((values * mass).sum() - mean) < 1e-8
    limits = values[np.searchsorted(mass.cumsum(), [0.025, 0.975])]
    return values, mass, limits


def cluster_counts(labels, hit, indices):
    """Return counts in each of the 1,024 contiguous 65,536-label blocks."""
    totals = np.zeros(1024, dtype=np.int64)
    events = np.zeros(1024, dtype=np.int64)
    for piece in chunks(len(indices)):
        ids = indices[piece]
        blocks = labels[ids] >> 16
        totals += np.bincount(blocks, minlength=1024)
        events += np.bincount(blocks[hit[ids]], minlength=1024)
    return totals, events


def lift_report(name, labels, hit, subset, full, reference):
    total, positives = full
    sampled, observed = cluster_counts(labels, hit, subset)
    n, h = int(total.sum()), int(positives.sum())
    k, count = len(subset), int(observed.sum())
    lift = count * n / (k * h)
    # Keep rankings and cutoffs fixed, deleting one index block at a time.
    leave = (count - observed) * (n - total) / ((k - sampled) * (h - positives))
    se = sqrt((len(leave) - 1) * float(leave.var()))
    values, mass, _ = reference
    tail = mass[values >= count].sum() if name == "Top" else mass[values <= count].sum()
    print(name, "hits", count, "rate", count / k, "lift", lift,
          "directional random-order tail", float(tail),
          "block 95% range", lift - 1.96 * se, lift + 1.96 * se)


def evaluate(name, order, labels, hit, full, reference):
    sorted_hits = hit[order]
    n, h = len(order), int(sorted_hits.sum())
    k = n // 10
    ranks = np.flatnonzero(sorted_hits)
    auc = (int(ranks.sum()) - h * (h - 1) // 2) / (h * (n - h))
    sd = sqrt((n + 1) / (12 * h * (n - h)))
    cuts = [i * n // 10 if i <= 5 else n - (10 - i) * n // 10 for i in range(11)]
    deciles = [int(sorted_hits[a:b].sum()) for a, b in zip(cuts, cuts[1:])]
    assert sum(deciles) == h
    print(name, "AUC", auc, "random-order SD", sd,
          "two-sided normal tail", 2 * NormalDist().cdf(-abs(auc - 0.5) / sd))
    print("Hits in ascending risk deciles", deciles)
    lift_report("Top", labels, hit, order[-k:], full, reference)
    lift_report("Bottom", labels, hit, order[:k], full, reference)
    return deciles, auc


def audit_control(labels, eligible, control, reported):
    """Use the independent archive reader and count winning pairs by binary search."""
    from proth_eta_band34 import records

    rows = np.fromiter((t for t, _ in records()), dtype="<u4")
    verified = np.zeros(len(labels), dtype=bool)
    verified[np.searchsorted(labels, rows)] = True
    verified &= eligible
    assert verified.sum() == 463_838
    inverse = np.empty_like(control)
    inverse[control] = np.arange(len(control), dtype="<u4")
    positive = np.sort(inverse[verified])
    other = np.sort(inverse[eligible & ~verified])
    wins = np.searchsorted(other, positive)
    auc = int(wins.sum()) / (len(positive) * len(other))
    ranks = wins + np.arange(len(positive))
    counts, baseline_auc = reported
    n = len(positive) + len(other)
    assert auc == baseline_auc
    assert np.count_nonzero(ranks >= n - n // 10) == counts[-1]
    assert np.count_nonzero(ranks < n // 10) == counts[0]
    print("Independent control AUC and outer decile counts reproduced")


def score(labels, train, heat, control):
    eligible, hit = holdout(labels, train)
    n, h = int(eligible.sum()), int(hit.sum())
    k = n // 10
    reference = random_reference(n, h, k)
    print("Base rate, decile size, expected hits", h / n, k, k * h / n)
    print("Random-order 95% counts and lifts", reference[2], reference[2] * n / (k * h))
    order = np.argsort(heat, kind="stable").astype("<u4")
    order = order[eligible[order]]
    ties = 0
    for piece in chunks(n - 1):
        adjacent = heat[order[piece.start:piece.stop + 1]]
        ties += int(np.count_nonzero(adjacent[1:] == adjacent[:-1]))
    print("Equal adjacent scores", ties)
    full = cluster_counts(labels, hit, order)
    evaluate("Diffusion", order, labels, hit, full, reference)
    del order
    baseline = evaluate("Control", control[eligible[control]], labels, hit, full, reference)
    audit_control(labels, eligible, control, baseline)


if __name__ == "__main__":
    ctx.threads = 1
    parser = argparse.ArgumentParser()
    parser.add_argument("--scores-only", action="store_true")
    options = parser.parse_args()
    start = process_time()
    dense_control()
    inputs = freeze()
    if not options.scores_only:
        score(*inputs)
        planted_control()
    print("CPU seconds", round(process_time() - start, 3))
