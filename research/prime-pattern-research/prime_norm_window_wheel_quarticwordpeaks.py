"""Charge independent CPU windows at the observed paired single-call peaks."""

from decimal import Decimal as D, localcontext
from itertools import accumulate
from math import isqrt

import prime_norm_window_wheel_quarticwordcost as price


steps = price.steps
flow = price.flow
SEEDS = (20261221320, 20261221321)
FIRST_KEYS = {216, 220, 236, 239, 240, 241, 242, 243, 244}
BYTE = (15, 15, 31, 38, 44, 69, 65, 32)
WORD = (9, 10, 18, 14, 17, 28, 25, 13)
ARMS = {"byte": [1000*t for t in BYTE], "word": [1000*t for t in WORD],
        "word+25%": [1250*t for t in WORD]}


def elapsed(offer, cost, prices):
    counts, generation, squares = steps.inputs(offer)
    rate, fixed, per_slot = cost
    done = available = 0
    for count, setup, units, scan in zip(counts, generation, squares, prices, strict=True):
        available += setup*flow.TICKS+count*(flow.SETUP+scan*flow.TICKS)
        done = max(done, available)+rate*units
    return (done+(fixed+per_slot*offer.count)*flow.SECOND)/flow.YEAR


def independently(offer, cost, prices):
    # Rebuild cutoffs, per-prime prices and exponents in ordinary seconds.
    rows, _ = offer.plan()
    rate, fixed, per_slot = cost
    stages, powers = [], []
    for (depth, end, slots, _), scan in zip(rows, prices, strict=True):
        bound = 1 << int(4*depth)
        cutoff = D(1+isqrt(isqrt(bound-1)))
        count = (cutoff/(cutoff.ln()-D("1.1"))).to_integral_value(rounding="ROUND_CEILING")
        stages.append((5*cutoff+count*(10000+scan))/10**9)
        size = 4*(83048201+4096*end)-1
        powers.append(D(rate)*size*slots/10**14)
    cuts = [(t+sum(powers[i:])+fixed+per_slot*offer.count)/31557600
            for i, t in enumerate(accumulate(stages))]
    return max(cuts), cuts.index(max(cuts))+1, sum(stages)/31557600


def check(offer, cost, prices):
    years = elapsed(offer, cost, prices)
    replay, release, cpu = independently(offer, cost, prices)
    assert abs(replay-years) < D("1e-48")
    print("Years, critical delivery, CPU years", round(years, 6), release, round(cpu, 6))
    return years


def select(cost):
    pool, floors = price.candidates()
    policies = {}
    years = {}
    for name, prices in ARMS.items():
        offer = min(pool, key=lambda item: elapsed(item, cost, prices))
        steps.verify(offer, floors)
        policies[name] = offer, 0, {(i, i): count for i, count in enumerate(steps.inputs(offer)[0])}
        print(name, "quarters, slots", offer.key, [row[2] for row in offer.plan()[0]])
        print("Total slots, squares, scores", offer.count, offer.work,
              *(round(x, 12) for x in offer.scores))
        print("At .99 rate", round(price.queue.cost.verify(
              steps.SHALLOW, offer.plan()[0], rate=D(".99"))[0], 12))
        years[name] = check(offer, cost, prices)
    report(years)
    return policies


def report(years):
    for name in ("word", "word+25%"):
        old, new = years["byte"], years[name]
        print(name, "years saved, %, factor, saved vs prior nominal",
              round(old-new, 6), round(100*(1-new/old), 6), round(old/new, 8),
              round(D("269031.044254")-new, 6))


def confirm(policies, cost):
    _, earlier = steps.draw_samples(FIRST_KEYS, price.word.FRESH)
    observations = price.measurements(policies, SEEDS, set.union(*earlier.values()))
    actual = [[0]*8 for _ in range(2)]
    for (i, j, _), samples in observations.items():
        assert i == j
        for arm in (0, 1):
            actual[arm][i] = max(actual[arm][i], max(t for row in samples for t in row[arm]))
    print("Fresh peaks on all intervals, ns", actual)
    years = {}
    for name, (offer, _, _) in policies.items():
        arm = int(name != "byte")
        prices = ARMS[name]
        values = [(t, prices[i]) for i, key in enumerate(offer.key)
                  for row in observations[i, i, key] for t in row[arm]]
        print(name, "visits, overruns before and after setup", len(values),
              sum(t > budget for t, budget in values),
              sum(t > budget+10000 for t, budget in values))
        worst = [max(scan, observed) for scan, observed in zip(prices, actual[arm], strict=True)]
        years[name] = check(offer, cost, worst)
    report(years)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    with localcontext() as context:
        context.prec = 60
        costs = price.matched_cost()
        plans = select(costs)
        confirm(plans, costs)
