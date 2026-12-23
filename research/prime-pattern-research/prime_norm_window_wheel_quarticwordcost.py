"""Price the paired word screen on the measured quarter-turn T4 queue."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from itertools import combinations_with_replacement
from pathlib import Path
from tempfile import TemporaryDirectory

import prime_norm_window_wheel_quarticturncost as turn
import prime_norm_window_wheel_quarticword as word


steps = turn.steps
flow = turn.flow
queue = turn.queue
SHORT = "1dd3f087a618455a9da4c401e82b3f6a"
LONG = "7b6682f0524f497f964e46829118222f"
CONTROL = D("1.6")
RATIO = D(".64605")
BYTE = D(".8")
WORD = D(".4")


def matched_cost():
    with redirect_stdout(None):
        samples = [turn.observations(SHORT, False)[0], turn.observations(LONG, True)[0]]
        cost = dict(turn.prices(samples))["turn"]
    print("T4 seconds per square, fixed, per slot", D(cost[0])/flow.SECOND, *cost[1:])
    return cost


def candidates():
    original, _ = steps.emit.plans()
    floors = steps.opening.frontier.scores(original, steps.SHALLOW, steps.opening.PAIRS)
    pool = []
    for tail in combinations_with_replacement(range(236, 245), 6):
        offer = steps.candidate(steps.ORIGINAL[:2]+tail, floors)
        if offer is not None:
            pool.append(offer)
    assert len(pool) == 3003
    return pool, floors


def report(label, prices):
    for old, new in ((CONTROL, WORD), (CONTROL, RATIO), (BYTE, WORD)):
        base, current = prices[old], prices[new]
        print(label, old, new, "years saved, %, factor", round(base-current, 6),
              round(100*(1-current/base), 6), round(base/current, 8))


def schedules(cost):
    pool, floors = candidates()
    policies = {}
    prices = {}
    for ns in (CONTROL, RATIO, BYTE, WORD):
        quotes = {}
        (price, winner), tried = steps.search(pool, cost, quotes, ns=ns)
        steps.verify(winner, floors)
        selected, cpu, mask, joins, calls = quotes[winner.key]
        assert selected == price
        policies[ns] = winner, mask, calls
        prices[ns] = price/flow.YEAR
        control = policies[CONTROL][0]
        if ns == CONTROL:
            assert round(prices[ns], 6) == D("269031.044254") and winner.count == 2181002
            assert steps.quote(winner, cost) == quotes[winner.key]
        frozen = steps.quote(control, cost, ns=ns)[0]/flow.YEAR
        rows, _ = winner.plan()
        lower = queue.cost.verify(steps.SHALLOW, rows, rate=D(".99"))[0]
        print("ns, years, CPU, frozen queue, tests saved", ns, round(prices[ns], 6),
              round(D(cpu)/flow.YEAR, 6), round(frozen, 6), control.count-winner.count)
        print("Quarters, slots", winner.key, [row[2] for row in rows])
        print("Squares, three scores, .99 sensitivity", winner.work,
              *(round(x, 12) for x in winner.scores), round(lower, 12))
        print("Mask, joins", mask, joins)
    report("Optimized", prices)
    return policies


def windows(calls):
    return {(i, j) for left, j in calls for i in range(left, j+1)}


def interval(i, j):
    return word.START+sum(queue.WIDTH[:i]), sum(queue.WIDTH[i:j+1])


def measurements(policies, seeds=word.FRESH, exclude=()):
    keys = {key for offer, _, _ in policies.values() for key in offer.key}
    excluded = {row[0] for row in word.sample()} | set(exclude)
    sample, selected = steps.draw_samples(keys, seeds, excluded)
    controls = set(queue.even.reference.SMALL)
    high = [p for p in sample if p not in controls]
    groups = {p: i//(len(high)//2) for i, p in enumerate(high)}
    needed = {(i, j, offer.key[i]) for offer, _, calls in policies.values()
              for i, j in windows(calls)}
    cases = []
    tags = []
    for i, j, key in sorted(needed):
        primes = [p for p in sample if p in selected[key] or p in controls]
        for index, p in enumerate(primes):
            cases.append((p, *interval(i, j), index % 2))
            tags.append((i, j, key))
    pairs = []
    checks = []
    observations = {}
    with TemporaryDirectory(prefix="quarticword-") as directory:
        program = word.even.compile_binary(Path(directory), "word")
        results = word.compare(program, cases)
        for case, tag, (hits, times, kept) in zip(cases, tags, results, strict=True):
            p, _, width, lead = case
            if p in controls:
                assert hits > 0
                checks.append(hits)
                continue
            assert min(map(min, times)) > 0
            observations.setdefault(tag, []).append(times)
            pairs.append((tuple(map(sum, times)), lead, groups[p]))
    print("Fresh primes, window-depth pairs, timed pairs, control visits",
          len(high), len(needed), len(pairs), len(checks))
    assert len(pairs) == 16*len(needed) and len(checks) == len(controls)*len(needed)
    for group in (pairs, *([row for row in pairs if row[k] == t] for k in (1, 2) for t in (0, 1))):
        ratio, median = word.summary([row[0] for row in group])
        assert ratio < 1 and median < 1
    return observations


def stress(policies, observations, cost):
    prices = {}
    for ns, (offer, mask, calls) in policies.items():
        arm = int(ns in (WORD, RATIO))
        peaks = {}
        ratios = []
        for i, j in sorted(windows(calls)):
            samples = observations[i, j, offer.key[i]]
            values = [t for times in samples for t in times[arm]]
            peaks[i, j] = max(values)
            limit = queue.SETUP+ns*interval(i, j)[1]
            ratios.extend(D(t)/limit for t in values)
        counts, generation, squares = steps.inputs(offer)
        stages = [g*flow.TICKS+d for g, d in zip(generation, flow.fees(mask, counts), strict=True)]
        for (i, j), amount in calls.items():
            worst = max(peaks[start, j] for start in range(i, j+1))
            stages[i] += amount*(queue.SETUP+worst)*flow.TICKS
        cpu = gpu = 0
        for stage, units in zip(stages, squares, strict=True):
            cpu += stage
            gpu = max(cpu, gpu)+units*cost[0]
        serial = (cost[1]+offer.count*cost[2])*flow.SECOND
        prices[ns] = (gpu+serial)/flow.YEAR
        print("ns, visits, overruns, peak ratio, CPU, years", ns, len(ratios),
              sum(v > 1 for v in ratios), round(max(ratios), 6),
              round(D(cpu)/flow.YEAR, 6), round(prices[ns], 6))
        print("Peaks in ns", sorted(peaks.items()))
    report("Peak stress", prices)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--physical", action="store_true")
    args = parser.parse_args()
    with localcontext() as context:
        context.prec = 60
        costs = matched_cost()
        plans = schedules(costs)
        if args.physical:
            stress(plans, measurements(plans), costs)
