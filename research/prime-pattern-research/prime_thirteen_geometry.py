"""Train on prime positions around x and test new generalized Fermat candidates (2x)^L + 1."""

from argparse import ArgumentParser
from dataclasses import dataclass
from hashlib import sha256
from time import process_time_ns as clock

import numpy as np

from gfn_core_rank import select
from gfn_sign_ranking import screen
from gfn_symmetric_grid import digest
from prime_thirteen_directions import STEP
from prime_thirteen_exponents import EXAMPLE, segment
from prime_thirteen_survival import REPLICATES, label_survivors
from structure import primes_through


PANELS = ((8, 60_000_000, 110_000_000), (16, 160_000_000, 210_000_000))
STRIPES = 96
SPAN = 13*STEP


@dataclass
class Panel:
    power: int
    x: np.ndarray
    stripe: np.ndarray
    oriented: np.ndarray
    pattern: np.ndarray
    deep: np.ndarray
    priority: np.ndarray
    common_ns: int
    masks_ns: int
    deep_ns: int


def patterns(x, start):
    """Sieve both flanks in short strips. Bit zero corresponds to row -6."""
    mask = np.zeros(len(x), dtype='<u2')
    for j in range(STRIPES):
        low = start+j*SPAN
        left, right = np.searchsorted(x, (low, low+SPAN))
        offsets = x[left:right]-low-6*STEP
        assert np.all((0 <= offsets) & (offsets < STEP))
        for side in (0, 1):
            first = low+7*side*STEP
            flags = segment(first, first+6*STEP)
            for r in range(6):
                bit = flags[offsets+r*STEP].astype(np.uint16)
                mask[left:right] |= bit << (6*side+r)
    reverse = np.zeros_like(mask)
    for j in range(12):
        reverse = (reverse << 1) | ((mask >> j) & 1)
    return mask, np.minimum(mask, reverse)


def prepare(power, start, *, train):
    assert start+STRIPES*SPAN < EXAMPLE
    begin = clock()
    centers = []
    for j in range(STRIPES):
        low = start+j*SPAN+6*STEP
        centers.append(low+np.flatnonzero(segment(low, low+STEP)))
    raw = np.concatenate(centers)
    n = power.bit_length()-1
    primes = [q for q in primes_through(4096) if (q-1) % (2*power) == 0]
    keep = screen(raw, 1, n, [q for q in primes if q <= 719])
    x = raw[keep]
    stripe = (x-start)//SPAN
    priority = np.empty(0)
    if not train:
        priority = np.random.default_rng(202612232000+power).random(len(raw))[keep]
    common_ns = clock()-begin
    begin = clock()
    masks, pattern = patterns(x, start)
    masks_ns = clock()-begin
    begin = clock()
    deep = screen(x, 1, n, [q for q in primes if q > 719])
    deep_ns = clock()-begin
    lengths = [((2*int(p))**power+1).bit_length() for p in (raw[0], raw[-1])]
    print("Panel, power, lengths", start, power, lengths)
    for name, values in (("raw", raw), ("719", x), ("4096", x[deep])):
        print(name, len(values), digest(values))
    print("Masks", sha256(masks.tobytes()).hexdigest(), "classes", len(np.unique(pattern)))
    print("Common, mask and deeper CPU ms", common_ns/1e6, masks_ns/1e6, deep_ns/1e6)
    return Panel(power, x, stripe, masks, pattern, deep, priority, common_ns, masks_ns, deep_ns)


def labels(panel):
    flags, costs = label_survivors(panel.power, panel.x, np.arange(len(panel.x)))
    assert np.all(~flags | panel.deep)
    return flags, costs


def fit(panel):
    flags, costs = labels(panel)
    start = clock()
    successes = np.bincount(panel.pattern[flags], minlength=4096)
    totals = np.bincount(panel.pattern, minlength=4096)
    rates = (successes+1)/(totals+20)
    training = panel.common_ns + panel.masks_ns + costs.sum() + clock()-start
    print("Fit CPU ms, decisions and replay", training/1e6, costs.sum(axis=0)/1e6)
    return rates, training


def freeze(panel, rates):
    start = clock()
    stripe_sizes = np.bincount(panel.stripe, minlength=STRIPES)
    quota = stripe_sizes//4
    common = panel.common_ns+clock()-start
    start = clock()
    groups = panel.stripe*13+np.bitwise_count(panel.pattern)
    sizes = np.bincount(groups, minlength=STRIPES*13).reshape(STRIPES, 13)
    boundaries = sizes.cumsum(axis=1)//4
    slots = np.diff(boundaries, axis=1, prepend=0).ravel()
    assert np.array_equal(boundaries[:, -1], quota)
    matched = common+panel.masks_ns+clock()-start

    choices, fees = {}, {}
    for name in ("rank", "matched", "uniform", "direct"):
        start = clock()
        if name in ("rank", "matched"):
            keys = (panel.priority, groups)
            if name == "rank":
                keys = (panel.priority, -rates[panel.pattern], groups)
            picks = select(np.lexsort(keys), groups, slots)
            setup = matched
        else:
            order = np.lexsort((panel.priority, panel.stripe))
            setup = common
            if name == "direct":
                order = order[panel.deep[order]]
                setup += panel.deep_ns
            picks = select(order, panel.stripe, quota)
        fees[name] = setup+clock()-start
        choices[name] = picks
        assert len(picks) == quota.sum()
        print(name, len(picks), digest(np.sort(panel.x[picks])))
    return choices, fees, groups, sizes.ravel(), slots


def uncertainty(power, sizes, slots, positive, ranked):
    valid = sizes > 0
    expected = np.zeros(len(sizes))
    expected[valid] = positive[valid]*slots[valid]/sizes[valid]
    means = expected.reshape(STRIPES, -1).sum(axis=1)
    active = slots > 0
    wins, losses = positive[active], (sizes-positive)[active]
    rng = np.random.default_rng(202612232100+power)
    chunks = [min(256, REPLICATES-i) for i in range(0, REPLICATES, 256)]
    tail = 0
    for count in chunks:
        draws = rng.hypergeometric(wins, losses, slots[active], size=(count, len(wins)))
        tail += np.count_nonzero(draws.sum(axis=1) >= ranked.sum())
    samples = rng.integers(0, STRIPES, size=(REPLICATES, STRIPES))
    ratios = ranked[samples].sum(axis=1)/means[samples].sum(axis=1)
    interval = np.quantile(ratios, [.025, .975])
    lift = ranked.sum()/means.sum()
    prob = (1+tail)/(REPLICATES+1)
    print("Matched mean, lift, interval, upper tail", means.sum(), lift, interval, prob)
    return lift >= 1.05 and interval[0] > 1 and prob < .025


def evaluate(panel, training, frozen):
    choices, fees, groups, sizes, slots = frozen
    flags, costs = labels(panel)
    positive = np.bincount(groups[flags], minlength=len(sizes))
    selected = choices["rank"]
    ranked = np.bincount(panel.stripe[selected[flags[selected]]], minlength=STRIPES)
    passed = uncertainty(panel.power, sizes, slots, positive, ranked)
    hits, prices = {}, {}
    for name, picks in choices.items():
        hits[name] = flags[picks].sum()
        decision, replay = costs[picks].sum(axis=0)
        total = fees[name]+decision+replay
        prices[name] = (total + (training if name == "rank" else 0))/hits[name]
        print(name, "hits, missed, recall, occupied stripes", hits[name], flags.sum()-hits[name],
              hits[name]/flags.sum(), len(np.unique(panel.stripe[picks[flags[picks]]])))
        print("Setup, decisions, replay, other labels ms", fees[name]/1e6, decision/1e6,
              replay/1e6, (costs.sum()-decision-replay)/1e6)
        print("Per prime ms excluding and including fit", total/hits[name]/1e6, prices[name]/1e6)
    schedule = (passed and hits["rank"] >= hits["direct"]
                and prices["rank"] < min(prices["uniform"], prices["direct"]))
    print("Evidence and schedule", bool(passed), bool(schedule))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--test", action="store_true", help="Evaluate only after both powers are frozen.")
    args = parser.parse_args()
    pending = []
    high = 0
    for power, first, second in PANELS:
        assert high <= first and first+STRIPES*SPAN <= second
        high = second+STRIPES*SPAN
        rates, training = fit(prepare(power, first, train=True))
        panel = prepare(power, second, train=False)
        pending.append((panel, training, freeze(panel, rates)))
    if args.test:
        for panel, training, frozen in pending:
            print("Holdout", panel.power)
            evaluate(panel, training, frozen)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable label, geometry and quota checks")
    main()
