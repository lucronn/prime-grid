"""Measure the incremental value of an ordered 13-row mask on archived outcomes."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from time import process_time_ns as clock

from gmpy2 import gcd, mpz
import numpy as np

from gfn_core_rank import select
from gfn_sign_ranking import screen
from gfn_symmetric_grid import digest
from prime_thirteen_center import fermat_masks
from prime_thirteen_exponents import segment
from prime_thirteen_survival import (
    BLOCKS, FOLLOWUP, PANELS, REPLICATES, WIDTH, label_survivors,
)
from prime_thirteen_survival_check import OFFSETS, prime, products
from structure import primes_through


# Published counts at the 4,096 cut and direct 8,192 selections.
REFERENCE = {
    211: (34512, 3459, 8584, 922), 212: (34713, 3577, 8628, 983),
    214: (34740, 3564, 8639, 946), 215: (34656, 3477, 8611, 934),
}


@dataclass
class Region:
    bits: int
    x: np.ndarray
    groups: np.ndarray
    priority: np.ndarray
    masks: np.ndarray
    deeper: np.ndarray
    setup: int
    features: int
    extension: int


def prepare(panel):
    start = clock()
    power, lower, upper, bits = panel
    assert power == 8
    raw = np.flatnonzero(segment(lower+1, upper+1))+lower+1
    assert len(raw) == BLOCKS*WIDTH and raw[-1] == upper
    primes = [q for q in primes_through(8192) if (q-1) % 16 == 0]
    keep = screen(raw, 1, 3, [q for q in primes if q <= 4096])
    x = raw[keep]
    groups = np.flatnonzero(keep)//WIDTH
    priorities = np.random.default_rng(202612231830+bits).random(len(raw))[keep]
    setup = clock()-start
    start = clock()
    masks = fermat_masks(2*x, 3)
    features = clock()-start
    assert not np.any(masks & (1 << OFFSETS.index(4*30030)))
    start = clock()
    deeper = screen(x, 1, 3, [q for q in primes if q > 4096])
    extension = clock()-start
    return Region(bits, x, groups, priorities, masks, deeper, setup, features, extension)


def fit(keys, flags):
    counts = np.bincount(keys, minlength=4096)
    wins = np.bincount(keys[flags], minlength=4096)
    return (wins*len(flags)+32*flags.sum()) / ((counts+32)*len(flags))


def train(region):
    flags, costs = label_survivors(8, region.x, np.arange(len(region.x)))
    assert flags.sum() == 3516
    start = clock()
    model = fit(region.masks, flags)
    training = region.setup+region.features+int(costs.sum())+(clock()-start)
    rng = np.random.default_rng(20261224401)
    shuffled = flags.copy()
    for block in np.split(shuffled, np.flatnonzero(np.diff(region.groups))+1):
        rng.shuffle(block)
    models = {"mask": model, "count": fit(np.bitwise_count(region.masks), flags),
              "shuffle": fit(region.masks, shuffled)}
    print("Training size, distinct masks, training CPU ms",
          len(flags), len(np.unique(region.masks)), training/1e6)
    return models, flags, training


def choices(region, models):
    start = clock()
    groups = region.groups
    quota = np.bincount(groups)//4
    base = region.setup+(clock()-start)
    assert len(quota) == BLOCKS and np.all(quota > 0)
    picks, fees = {}, {}
    for name in ("uniform", "mask", "direct", "combined", "count", "shuffle"):
        start = clock()
        extended = name not in ("uniform", "mask")
        ranked = name not in ("uniform", "direct")
        indices = np.flatnonzero(region.deeper) if extended else np.arange(len(groups))
        keys = (region.priority[indices], groups[indices])
        if ranked:
            model = models["mask" if name == "combined" else name]
            codes = region.masks[indices]
            if name == "count":
                codes = np.bitwise_count(codes)
            keys = (keys[0], -model[codes], keys[1])
        order = indices[np.lexsort(keys)]
        selected = select(order, groups, quota)
        fees[name] = base+(clock()-start)
        if extended:
            fees[name] += region.extension
        if ranked:
            fees[name] += region.features
        assert np.array_equal(np.bincount(groups[selected]), quota)
        picks[name] = selected
        print("Frozen", region.bits, name, digest(np.sort(region.x[selected])))
    return quota, picks, fees


def audit(region, flags, screens):
    # Whole integers and gcds instead of the vectorized small-prime sieve.
    for i, x in enumerate(region.x.tolist()):
        value = mpz(2*x)**8+1
        assert value.bit_length() == region.bits and gcd(value, screens[4096]) == 1
        assert (gcd(value, screens[8192]) == 1) == region.deeper[i]
        mask = sum(1 << j for j, step in enumerate(OFFSETS) if gcd(value+step, screens[719]) == 1)
        assert mask == region.masks[i]
        assert prime(x, 8) == flags[i]


def exact_model(training, labels):
    counts = Counter(training.masks.tolist())
    hits = Counter(training.masks[labels].tolist())
    prior = Fraction(int(labels.sum()), len(labels))
    return [(hits[m]+32*prior)/(counts[m]+32) for m in range(4096)]


def check_order(region, quota, picks, exact):
    # Python fractions and block lists avoid the numerical fit and global sort.
    scores = [exact[m] for m in region.masks]
    for block, size in enumerate(quota):
        indices = np.flatnonzero(region.groups == block).tolist()
        order = sorted(indices, key=lambda i: (-scores[i], region.priority[i]))
        deep = [i for i in order if region.deeper[i]]
        for name, pool in (("mask", order), ("combined", deep)):
            chosen = picks[name]
            assert pool[:size] == chosen[region.groups[chosen] == block].tolist()


def diagnostics(sizes, positives, quota, hits):
    expected = positives*quota/sizes
    rng = np.random.default_rng(20261224402)
    chunks = [min(256, REPLICATES-i) for i in range(0, REPLICATES, 256)]
    tail = 0
    for n in chunks:
        shuffled = rng.hypergeometric(positives, sizes-positives, quota, size=(n, *sizes.shape))
        tail += int(np.count_nonzero(shuffled.sum(axis=(1, 2)) >= hits.sum()))
    intervals = []
    regions = np.arange(len(sizes))[None, :, None]
    for n in chunks:
        index = rng.integers(0, BLOCKS, size=(n, *sizes.shape))
        total = hits[regions, index].sum(axis=(1, 2))
        mean = expected[regions, index].sum(axis=(1, 2))
        intervals.extend(total/mean)
    low, high = np.quantile(intervals, [.025, .975])
    omitted = (hits.sum()-hits.sum(axis=1))/(expected.sum()-expected.sum(axis=1))
    lift = hits.sum()/expected.sum()
    p = (tail+1)/(REPLICATES+1)
    print("Expected, lift, null tail, interval, omission range",
          expected.sum(), lift, p, low, high, omitted.min(), omitted.max())
    return lift >= 1.05 and p < .025 and low > 1


def main():
    training = prepare(PANELS[0])
    models, labels, train_cost = train(training)
    regions = [prepare(panel) for panel in FOLLOWUP]
    frozen = [choices(region, models) for region in regions]
    recovered = [label_survivors(8, r.x, np.arange(len(r.x))) for r in regions]
    start = clock()
    screens = products((719, 4096, 8192))
    audit(training, labels, screens)
    exact = exact_model(training, labels)
    for r, (quota, picks, _), (flags, _) in zip(regions, frozen, recovered, strict=True):
        audit(r, flags, screens)
        check_order(r, quota, picks, exact)
        assert (len(r.x), flags.sum(), quota.sum(), flags[picks["direct"]].sum()) == REFERENCE[r.bits]
    print("Integer audit CPU s", (clock()-start)/1e9)
    quota = np.array([result[0] for result in frozen])
    sizes = np.array([np.bincount(r.groups) for r in regions])
    deep = np.array([np.bincount(r.groups[r.deeper]) for r in regions])
    positives = np.array([np.bincount(r.groups[flags], minlength=BLOCKS)
                          for r, (flags, _) in zip(regions, recovered, strict=True)])
    print("Slots, all proved, screened, deeper", quota.sum(), positives.sum(), sizes.sum(), deep.sum())
    print("Evaluation setup, features, extension, label CPU ms",
          sum(r.setup for r in regions)/1e6, sum(r.features for r in regions)/1e6,
          sum(r.extension for r in regions)/1e6, sum(c.sum() for _, c in recovered)/1e6)
    hits, per_prime = {}, {}
    evidence = False
    for name in frozen[0][1]:
        blocks = []
        setup = decisions = replays = 0
        for r, (_, picks, fees), (flags, costs) in zip(regions, frozen, recovered, strict=True):
            selected = picks[name]
            blocks.append(np.bincount(r.groups[selected[flags[selected]]], minlength=BLOCKS))
            setup += fees[name]
            decisions += costs[selected, 0].sum()
            replays += costs[selected, 1].sum()
        hits[name] = np.array(blocks)
        total = hits[name].sum()
        print(name, "by region, total, missed, recall",
              *hits[name].sum(axis=1), total, positives.sum()-total, total/positives.sum())
        if name in ("mask", "combined", "uniform", "direct"):
            cost = setup+decisions+replays
            fit_cost = train_cost if name in ("mask", "combined") else 0
            per_prime[name] = (cost+fit_cost)/total
            print("Setup, decisions, replays, per prime without and with training CPU ms",
                  setup/1e6, decisions/1e6, replays/1e6, cost/total/1e6, per_prime[name]/1e6)
        if name in ("mask", "combined"):
            passed = diagnostics(sizes if name == "mask" else deep, positives, quota, hits[name])
            if name == "combined":
                evidence = passed
    direct_wins = hits["combined"].sum(axis=1) > hits["direct"].sum(axis=1)
    controls = max(hits[name].sum() for name in ("count", "shuffle"))
    advance = evidence and direct_wins.all() and hits["combined"].sum() > controls
    print("Regions beating direct, evidence, advance, schedule",
          direct_wins.sum(), bool(evidence), bool(advance),
          bool(advance and per_prime["combined"] < per_prime["direct"]))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable independent checks")
    main()
