"""Test the six-neighbor rule on two unseen ranges and audit identical masks."""

from argparse import ArgumentParser
from time import process_time_ns as clock

from flint import ctx
import numpy as np

from gfn_core_rank import select
from gfn_symmetric_grid import digest
from prime_thirteen_geometry import STRIPES, SPAN, labels, prepare, uncertainty


SAMPLES = ((8, 250_000_000), (16, 290_000_000))


def freeze(panel):
    start = clock()
    dense = np.flatnonzero(np.bitwise_count(panel.oriented) >= 6)
    slots = np.bincount(panel.stripe[dense], minlength=STRIPES)
    fees = {"dense": panel.common_ns+panel.masks_ns+clock()-start}
    choices = {"dense": dense}
    for name in ("uniform", "direct"):
        start = clock()
        order = np.lexsort((panel.priority, panel.stripe))
        setup = panel.common_ns
        if name == "direct":
            order = order[panel.deep[order]]
            setup += panel.deep_ns
        choices[name] = select(order, panel.stripe, slots)
        fees[name] = setup+clock()-start
    for name, picks in choices.items():
        assert np.array_equal(np.bincount(panel.stripe[picks], minlength=STRIPES), slots)
        print(name, len(picks), digest(np.sort(panel.x[picks])))
    return choices, fees, slots


def collisions(panel, dense, flags):
    masks = panel.oriented[dense]
    hits = np.bincount(masks[flags[dense]], minlength=4096)
    total = np.bincount(masks, minlength=4096)
    mixed = (hits > 0) & (hits < total)
    print("Distinct exact masks, mixed, primes in mixed, composites in mixed",
          np.count_nonzero(total), mixed.sum(), hits[mixed].sum(), (total-hits)[mixed].sum())
    if mixed.any():
        mask = np.flatnonzero(mixed)[0]
        indices = dense[masks == mask]
        prime = indices[flags[indices]][0]
        composite = indices[~flags[indices]][0]
        print("Mask, prime output x, composite output x", f"{mask:012b}",
              panel.x[prime], panel.x[composite])


def evaluate(panel, frozen):
    choices, fees, slots = frozen
    flags, costs = labels(panel)
    dense = choices["dense"]
    sizes = np.bincount(panel.stripe, minlength=STRIPES)
    positives = np.bincount(panel.stripe[flags], minlength=STRIPES)
    counts = np.bincount(panel.stripe[dense[flags[dense]]], minlength=STRIPES)
    passed = uncertainty(panel.power, sizes, slots, positives, counts)
    collisions(panel, dense, flags)
    hits, price = {}, {}
    for name, picks in choices.items():
        hits[name] = flags[picks].sum()
        decisions, replay = costs[picks].sum(axis=0)
        total = fees[name]+decisions+replay
        price[name] = total/hits[name]
        print(name, "hits, missed, recall, occupied stripes", hits[name], flags.sum()-hits[name],
              hits[name]/flags.sum(), len(np.unique(panel.stripe[picks[flags[picks]]])))
        print("Setup, decisions, replay, unselected labels and cost per prime ms",
              fees[name]/1e6, decisions/1e6, replay/1e6,
              (costs.sum()-decisions-replay)/1e6, price[name]/1e6)
    schedule = (passed and hits["dense"] >= hits["direct"]
                and price["dense"] < min(price["uniform"], price["direct"]))
    print("Evidence and schedule", bool(passed), bool(schedule))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--labels", action="store_true", help="Classify after both sets are frozen")
    args = parser.parse_args()
    ctx.threads = 1
    assert SAMPLES[0][1]+STRIPES*SPAN <= SAMPLES[1][1]
    pending = []
    for power, start in SAMPLES:
        panel = prepare(power, start, train=False)
        pending.append((panel, freeze(panel)))
    if args.labels:
        for panel, frozen in pending:
            evaluate(panel, frozen)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable panel and verification checks")
    main()
