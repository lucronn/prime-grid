"""Check small-divisor ranking at realistic retention and reproduce the top-quarter test."""

from dataclasses import dataclass
from math import ceil, log1p
from time import process_time_ns as clock

import numpy as np

from gfn_core_rank import select
from gfn_discovery_support import (BLOCKS, PAIRS, SIDE, decisions, digest, eligible, features,
                                   population, train)


CUTOFFS = (235000, 281000, 338000, 364000, 415000, 435000, 457000, 480000)
REPS = 8191


@dataclass
class Outcome:
    selected: np.ndarray
    fee: int


def order_panel(panel, model, seed):
    """Apply the locked model to the common pool. Each time includes candidate preparation."""
    start = clock()
    cores = panel.cores
    priority = np.random.default_rng(seed).random(len(cores))
    panel.common[panel.common] = eligible(cores[panel.common], panel.power, 257, 2048)
    pool = np.flatnonzero(panel.common)
    groups = pool//SIDE**2
    sizes = np.bincount(groups, minlength=BLOCKS)
    setup = panel.setup+clock()-start
    start = clock()
    uniform = np.lexsort((priority[pool], groups))
    uniform_fee = setup+clock()-start
    start = clock()
    codes = features(cores[pool])
    scores = sum(table[9*codes[a]+codes[b]] for (a, b), table in zip(PAIRS, model, strict=True))
    ranked = np.lexsort((priority[pool], -scores, groups))
    ranking_fee = setup+clock()-start
    policies = []
    for quota, limit in ((sizes-sizes//16, 2560), (sizes//4, 4096)):
        start = clock()
        live = eligible(cores[pool], panel.power, 2048, limit)
        direct = uniform[live[uniform]]
        direct_fee = uniform_fee+clock()-start
        arms = {}
        for name, order, price in (("uniform", uniform, uniform_fee),
                                   ("rank", ranked, ranking_fee), ("direct", direct, direct_fee)):
            start = clock()
            selected = pool[select(order, groups, quota)]
            arms[name] = Outcome(selected, price+clock()-start)
            assert len(selected) <= quota.sum()
        assert len(arms["rank"].selected) == len(arms["uniform"].selected) == quota.sum()
        policies.append(arms)
    return sizes, policies, pool[live]


def frozen():
    training, axes = population(4, 262144)
    seen = set(axes)
    for power, cutoff in ((8, 314572), (16, 393216)):
        _, axes = population(power, cutoff)
        seen.update(axes)
    model, fee = train(training)
    records = []
    for index, cutoff in enumerate(CUTOFFS):
        panel, axes = population(8 if index%2 == 0 else 16, cutoff)
        assert min(axes[:BLOCKS*SIDE]) >= 235000 > max(axes[BLOCKS*SIDE:])
        assert seen.isdisjoint(axes)
        seen.update(axes)
        sizes, policies, final_pool = order_panel(panel, model, 20261222050+index)
        records.append((panel, sizes, policies, final_pool))
    assert len(seen) == (len(CUTOFFS)+3)*2*BLOCKS*SIDE
    for power in (8, 16):
        for stage in (0, 1):
            hashes = []
            for name in ("uniform", "rank", "direct"):
                selected = [panel.cores[policies[stage][name].selected]
                            for panel, _, policies, _ in records if panel.power == power]
                hashes.append(digest(np.concatenate(selected)))
            print("Frozen", power, stage, *hashes)
    return records, fee


def compare(power, records, training, stage):
    sizes = np.concatenate([row[1] for row in records])
    hits = np.concatenate([flags.reshape(BLOCKS, -1).sum(axis=1) for *_, flags, costs in records])
    quota = sizes//4 if stage else sizes-sizes//16
    mean = hits*quota/sizes
    print("Power, stage, pool, total primes, quota, expected", power, stage, sizes.sum(),
          hits.sum(), quota.sum(), round(mean.sum(), 6))
    for name in ("uniform", "rank", "direct"):
        found, fees = [], np.zeros(4, dtype=np.int64)
        slots = 0
        for _, _, policies, flags, costs in records:
            arm = policies[stage][name]
            picks = arm.selected
            slots += len(picks)
            found.extend(np.bincount(picks[flags[picks]]//SIDE**2, minlength=BLOCKS))
            tests, replay = costs[picks].sum(axis=0)
            fees += (arm.fee, tests, replay, costs.sum()-tests-replay)
        if name == "rank":
            fees[0] += training
            target = np.array(found)
        total = sum(found)
        paid = fees[:3].sum()
        print(name, "idle, hits, recall, missed, blocks, lift", quota.sum()-slots, total,
              round(total/hits.sum(), 6), hits.sum()-total, np.count_nonzero(found),
              round(total/mean.sum(), 6))
        print("Setup, test, replay, discarded, total, per hit ms",
              *(round(t/1e6, 5) for t in (*fees, paid, paid/total)))
    rng = np.random.default_rng(20261222070+power+100*stage)
    # Sampling the smaller side reduces the work for the high-retention arm.
    draws = quota if stage else sizes-quota
    null = rng.hypergeometric(hits, sizes-hits, draws, size=(REPS, len(sizes))).sum(axis=1)
    tail = null >= target.sum() if stage else null <= hits.sum()-target.sum()
    samples = rng.integers(0, len(sizes), size=(REPS, len(sizes)))
    ratios = target[samples].sum(axis=1)/mean[samples].sum(axis=1)
    print("Shuffle p, 95% block interval", (1+tail.sum())/(REPS+1), *np.quantile(ratios, [.025, .975]))


def example():
    """Conserve prime mass across two tiers at the nominal projected supply."""
    supply, quota = 1_673_666, 1_562_424
    higher = supply//4
    baseline = 1-0.5**(1/quota)
    boosted = 1.07*baseline
    lower = (supply*baseline-higher*boosted)/(supply-higher)
    required = quota*log1p(-baseline)
    rest = ceil((required-higher*log1p(-boosted))/log1p(-lower))
    assert higher*log1p(-boosted)+rest*log1p(-lower) <= required
    assert higher*log1p(-boosted)+(rest-1)*log1p(-lower) > required
    saved = quota-higher-rest
    print("Hypothetical jobs, saved, percent", higher+rest, saved, 100*saved/quota)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable holdout and proof checks")
    panels, fee = frozen()
    for power in (8, 16):
        results = []
        for panel, sizes, policies, final_pool in panels:
            if panel.power == power:
                flags, costs = decisions(panel)
                assert flags[final_pool].sum() == flags.sum()
                results.append((panel, sizes, policies, flags, costs))
        for stage in (0, 1):
            compare(power, results, fee, stage)
    example()
