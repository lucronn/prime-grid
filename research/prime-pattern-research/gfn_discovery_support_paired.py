"""Replay the high quota and measure the extra primes gained or lost by reranking."""

from collections import defaultdict
from itertools import product
from math import comb
from time import process_time_ns as clock

import numpy as np

import gfn_discovery_support as original
from gfn_core_rank import select
from gfn_discovery_support_check import (
    PANELS, TAIL_CUTOFFS, TAIL_DEPTHS, decisions, digest, fit, population, prime, score,
)


# Ordered ranking and direct selections from the high-retention run.
EXPECTED = {
    8: (
        "277228890830aebbced1eafab6b6304a42370e5a6e5af5291f40706f367c6342",
        "9b2570d5e62376314dc795fc08337309f89428061b02ad99ef0d0a16eed5b979",
    ),
    16: (
        "b1019c8a2a845f3f96e61a311596db08596af5c7fc00f05b8ecbb8d2077e43c6",
        "ed590bfed5dd1a8186f023fed375c5f1d85f2b5257551da1e226ee5356d8395f",
    ),
}


def freeze():
    seen_p, seen_u, seen_cores = set(), set(), set()
    training = population(*PANELS[0], seen_p, seen_u, seen_cores)
    tables = fit(training, decisions(4, training))
    recorded = defaultdict(list)
    panels = []
    for i, cutoff in enumerate(TAIL_CUTOFFS):
        power, _, bits = PANELS[1+i%2]
        blocks = population(power, cutoff, bits, seen_p, seen_u, seen_cores,
                            depths=TAIL_DEPTHS, seed=20261222050+i)
        removed = defaultdict(set)
        combined_picks = []
        for rows in blocks:
            quota = len(rows)-len(rows)//16
            random_order = sorted(rows, key=lambda r: r.priority)
            ranked = sorted(random_order, key=lambda r: -score(r.core, tables))
            direct = [r for r in random_order if r.depth >= 2560]
            combined = [r for r in ranked if r.depth >= 2560]
            for name, order in (("rank", ranked), ("direct", direct), ("combined", combined)):
                assert len(order) >= quota
                chosen = order[:quota]
                recorded[power, name].extend(r.core for r in chosen)
                removed[name].update(set(rows).difference(chosen))
            combined_picks.extend(r.core for r in combined[:quota])
        panels.append((power, cutoff, removed, combined_picks))
    for power, expected in EXPECTED.items():
        assert tuple(digest(recorded[power, arm]) for arm in ("rank", "direct")) == expected
        print("Frozen combined", power, len(recorded[power, "combined"]),
              digest(recorded[power, "combined"]))
    return panels


def compare(panels):
    tested = 0
    differences = defaultdict(list)
    checks = []
    for power, cutoff, removed, combined_picks in panels:
        changing = set.union(*removed.values()) - set.intersection(*removed.values())
        tested += len(changing)
        positives = {r for r in changing if prime(r, power)}
        assert all(r.depth == 4096 for r in positives)
        for arm in ("rank", "combined"):
            # Each gain was discarded by the direct policy and kept by this arm.
            gains = removed["direct"] - removed[arm]
            losses = removed[arm] - removed["direct"]
            assert len(gains) == len(losses)
            won, lost = len(gains & positives), len(losses & positives)
            differences[power, arm].append((len(gains), won, lost))
            print(cutoff, arm, "gained, lost, net", won, lost, won-lost)
        swapped = removed["combined"] ^ removed["direct"]
        checks.append((power, cutoff, combined_picks, {r.core for r in swapped & positives}))
    print("Distinct rows rechecked", tested)
    for (power, arm), values in differences.items():
        rows, gains, losses = map(sum, zip(*values, strict=True))
        print(power, arm, "swaps, gained, lost, net", rows, gains, losses, gains-losses)
    for arm in ("rank", "combined"):
        changes = [won-lost for power in EXPECTED for _, won, lost in differences[power, arm]]
        total = sum(changes)
        print(arm, "total, leave-one-panel-out range", total, total-max(changes), total-min(changes))
        sums = [sum(values) for values in product(*[(d, -d) for d in changes])]
        print("Two-sided panel flips", sum(abs(s) >= abs(total) for s in sums)/len(sums))
    return checks


def swap_distribution(swaps):
    """Count possible placements of a fixed number of prime labels per block."""
    counts = np.array([1], dtype=object)
    total = 1
    for half, hits in swaps:
        ways = [comb(half, k)*comb(half, hits-k) for k in range(hits+1)]
        counts = np.convolve(counts, np.asarray(ways, dtype=object))
        total *= comb(2*half, hits)
    assert sum(counts) == total
    return counts


def replay_panel(index, tables, power, cutoff, expected_picks, expected_primes):
    """Recompute both orders with arrays, then check the swapped prime identities."""
    panel, _ = original.population(power, cutoff)
    data = panel.cores
    priorities = np.random.default_rng(20261222050+index).random(len(data))
    pool = np.flatnonzero(panel.common)
    common = pool[original.eligible(data[pool], power, 257, 2048)]
    block_size = original.SIDE**2
    sizes = np.bincount(common//block_size, minlength=original.BLOCKS)
    quota = sizes-sizes//16
    live = common[original.eligible(data[common], power, 2048, 2560)]
    groups = live//block_size
    order = np.lexsort((priorities[live], groups))
    direct = live[select(order, groups, quota)]
    start = clock()
    codes = original.features(data[live])
    scores = sum(table[9*codes[i]+codes[j]]
                 for (i, j), table in zip(original.PAIRS, tables, strict=True))
    ranked = np.lexsort((priorities[live], -scores, groups))
    combined = live[select(ranked, groups, quota)]
    scoring = clock()-start
    assert data[combined].tolist() == expected_picks
    gained = np.setdiff1d(combined, direct)
    lost = np.setdiff1d(direct, combined)
    panel.common[:] = False
    panel.common[gained] = True
    panel.common[lost] = True
    flags, _ = original.decisions(panel)
    assert set(data[flags].tolist()) == expected_primes
    half = np.bincount(gained//block_size, minlength=original.BLOCKS)
    assert np.array_equal(half, np.bincount(lost//block_size, minlength=original.BLOCKS))
    hits = flags.reshape(original.BLOCKS, -1).sum(axis=1)
    swaps = list(zip(half.tolist(), hits.tolist(), strict=True))
    return data[direct], swaps, int(flags[gained].sum()), scoring


def replay(checks):
    tables, training = original.train(original.population(4, 262144)[0])
    print("Training ms", training/1e6)
    pooled, pooled_wins = np.array([1], dtype=object), 0
    for power in EXPECTED:
        direct, swaps = [], []
        wins = scoring = 0
        for index, check in enumerate(checks):
            if check[0] != power:
                continue
            ordered, blocks, gained, elapsed = replay_panel(index, tables, *check)
            direct.extend(ordered)
            swaps.extend(blocks)
            wins += gained
            scoring += elapsed
        assert digest(direct) == EXPECTED[power][1]
        counts = swap_distribution(swaps)
        print(power, "wins, upper tail, scoring ms", wins, sum(counts[wins:])/sum(counts),
              scoring/1e6)
        pooled = np.convolve(pooled, counts)
        pooled_wins += wins
    print("Pooled upper tail", sum(pooled[pooled_wins:])/sum(pooled))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable quota, hash and proof checks")
    replay(compare(freeze()))
