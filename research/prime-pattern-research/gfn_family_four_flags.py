"""Upper limits and out-of-block tests of combined public grid flags."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

import numpy as np

import gfn_family_four_gaps as gaps
import gfn_family_four_lines as lines
import gfn_family_four_overlays as overlays


N, H, PICKS = 4_542_689, 4_093_353, 2_271_257
LOSS = Fraction(H, 100)
SEED = 20261223501


def reconstruct():
    with redirect_stdout(None):
        board, cell, live = lines.training()
        heights, group, density, complete = lines.rankings(board, cell, live)
        _, second, spacing = gaps.rankings(live)
        _, third, peers = overlays.rankings(live, cell, overlays.overlays(board))
    assert len(live) == N and np.array_equal(group, second) and np.array_equal(group, third)
    singles = {"overlay": peers["matched"], "random peers": peers["random-peers"],
               "span": spacing["span"], "rising": density["up-full"], "line": complete["union"]}
    spacing.pop("random")
    density.pop("random")
    complete.pop("union")
    full = [peers["matched"], *spacing.values(), *density.values()]
    rules = {4: [singles[k] for k in ("overlay", "span", "rising", "line")],
             13: full, 17: full+list(complete.values())}
    for width, masks in rules.items():
        assert len(masks) == width
        print("Before endpoint, flags and digest", width, sha256(b"".join(masks)).hexdigest())
    return live, heights, group, singles, rules


def fractional(values, weights, budget, order, verify=True):
    """Allow randomization inside a tied bin. Check optimality with an exact dual."""
    costs = np.cumsum(weights[order])
    k = np.searchsorted(costs, budget.numerator//budget.denominator, side="right")
    left = budget-(int(costs[k-1]) if k else 0)
    boundary = order[k]
    price = Fraction(int(values[boundary]), int(weights[boundary]))
    result = int(values[order[:k]].sum())+price*left
    if verify:
        # No int64 product here exceeds N². A bin may have zero cost.
        excess = values*price.denominator-weights*price.numerator
        upper = price*budget+Fraction(int(np.maximum(excess, 0).sum()), price.denominator)
        assert result == upper
    return result


def optimum(size, hits):
    assert size.sum() == N and hits.sum() == H and np.all(size > 0)
    by_rate = np.argsort(hits/size)
    dropped = fractional(size-hits, hits, LOSS, by_rate)
    kept = fractional(hits, size, Fraction(PICKS), by_rate[::-1])
    if len(size) == 2:
        reverse = fractional(size-hits, hits, LOSS, by_rate[::-1], verify=False)
        assert dropped >= reverse
    return float(dropped-Fraction(N-H, 100)), float(100*(kept*N/(PICKS*H)-1))


def lookup(keys, passed, test):
    scores = np.zeros(N)
    for mask in (test, ~test):
        train = ~mask
        size = np.bincount(keys[train], minlength=int(keys.max())+1)
        hits = np.bincount(keys[train & passed], minlength=len(size))
        rates = (hits+10*hits.sum()/size.sum())/(size+10)
        scores[mask] = rates[keys[mask]]
    return scores


def main(path):
    live, heights, group, singles, rules = reconstruct()
    survivors = lines.load(path, "<u8", lines.REFERENCE[40][2])
    passed = np.zeros(N, bool)
    passed[live.searchsorted(survivors)] = True
    assert np.array_equal(live[passed], survivors)
    print("Uniform 1% discard, survivors and known composites", float(LOSS), (N-H)/100)
    for name, mask in singles.items():
        key = np.unpackbits(mask, count=N)
        size = np.bincount(key)
        hits = np.bincount(key[passed])
        print(name, size[1], hits[1], "extra removals, half lift %", *optimum(size, hits))

    rng = np.random.default_rng(SEED)
    ties = np.random.default_rng(SEED+1)
    blocks, region = np.unique(heights, return_inverse=True)
    assert (len(heights), len(blocks)) == (343, 49)
    fold = (heights & 1).astype(bool)
    sample = np.random.default_rng(SEED+2).integers(len(blocks), size=(9999, len(blocks)))
    size = np.bincount(group)
    quota = size//2
    expected = quota*np.bincount(group[passed])/size
    parts = np.split(np.argsort(group, kind="stable"), size.cumsum()[:-1])
    for part in parts:
        ties.shuffle(part)

    def measure(name, scores):
        hits = []
        for part, count in zip(parts, quota, strict=True):
            order = part if scores is None else part[np.argsort(-scores[part], kind="stable")]
            hits.append(passed[order[:count]].sum())
        hits = np.array(hits)
        assert quota.sum() == PICKS
        lifts = [100*(hits[m].sum()/expected[m].sum()-1) for m in (fold, ~fold)]
        actual = np.bincount(region, weights=hits)[sample].sum(axis=1)
        null = np.bincount(region, weights=expected)[sample].sum(axis=1)
        limits = np.quantile(100*(actual/null-1), [.025, .975])
        print("Transfer", name, "hits, odd/even, total %, interval, replicate",
              hits.sum(), *map(float, lifts), 100*(hits.sum()/expected.sum()-1),
              *map(float, limits), bool(min(lifts) >= 1 and limits[0] > 0))

    measure("shuffled", None)
    for width, masks in rules.items():
        keys = np.zeros(N, np.int32)
        for mask in masks:
            keys *= 2
            keys += np.unpackbits(mask, count=N)
        counts = np.bincount(keys)
        hits = np.bincount(keys[passed], minlength=len(counts))
        present = counts > 0
        counts, hits = counts[present], hits[present]
        actual = optimum(counts, hits)
        simulated = [optimum(counts, rng.multivariate_hypergeometric(counts, H)) for _ in range(199)]
        print("Hindsight bits, bins, minimum, extra removals, half lift %",
              width, len(counts), min(counts), *actual)
        for index, label in enumerate(("extra", "lift")):
            distribution = np.array(simulated)[:, index]
            print("Pooled shuffle", label, *map(float, np.quantile(distribution, [.025, .5, .975])),
                  "tail", (1+np.count_nonzero(distribution >= actual[index]))/200)
        measure(width, lookup(keys, passed, fold[group]))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable all replay and dual checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path, help="Published sorted 40-bit survivors")
    main(parser.parse_args().live)
