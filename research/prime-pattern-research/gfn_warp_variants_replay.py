"""Check dense and quartet timings against the prior named-register T4 square."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import localcontext
from functools import partial

import gfn_inverse_price as pricing
import gfn_warp_soak_replay as soak
from gfn_warp_replay import calibrated_rates, interval_rates, receipt_parser
from gfn_warp_soak_replay import print_rates
from gfn_warp_variants_t4 import configuration


MANIFESTS = {
    "four": {"e2a49e35ba97bbeaad9fb76dca88690476827c66cee8b0c4baca921cfbac45f4"},
    "one": {"3a46150c09a1f35986b1b506ce63355cdd981777117a6a2fced1237a40e729e5"},
}
SOAK = {
    "four": "0b6df74812c54bcdb1b02af0e4c5b486",
    "one": "bc53675c4e9c4effa10a740c6c95a801",
}
NAMES = ("dense", "paired", "quartet")
KERNEL_IDS = ((0, 1, 2, 8, 9), (0, 1, 2, 3, 4), (5, 6, 7, 10, 11))
parser = receipt_parser(configuration, MANIFESTS)
parser.KERNELS += tuple(
    (256, 15, f"{prefix}5carryILb{paired}ELi{multiplier}E")
    for prefix, paired in (("11dense_carry", 0), ("10quad_carry", 1))
    for multiplier in (1, 3)
)
parser.measurements = partial(soak.measurements, reader=parser, damage=18)


def previous():
    """Reconstruct the previously adopted prices from all four released receipts."""
    with redirect_stdout(None):
        repeats = [soak.parser.replay(point, attempt) for point, attempt in SOAK.items()]
        rates, draw, export = calibrated_rates(soak.archived_trials(), repeats)
    return rates[2], draw, export


def gain(rows, arm):
    times = parser.totals(rows)
    return 100*(1-times[arm]/times[1])


def order_check(samples):
    """Pair orders with the dense slot fixed, swapping the other two engines."""
    means = {order: parser.mean_rates([s for s in samples if s.order == order])
             for order in parser.ORDERS}
    savings = []
    for order, times in means.items():
        if order.index("1") < order.index("2"):
            counterpart = means[order.translate(str.maketrans("12", "21"))]
            ratio = times[2]*counterpart[2]/(times[1]*counterpart[1])
            savings.append(100*(1-ratio.sqrt()))
    print_rates("Diagnostic quartet savings % swapping paired and quartet slots", savings)


def evaluate(result):
    rows = [s for s in result.slices if s.block >= 4]
    assert sum(s.count for s in rows) == 6240 and len(result.kernels) == 12
    print_rates("Scored ms in dense, paired, quartet order", parser.totals(rows))
    drift = [[], [], []]
    relative = {}
    for arm in (0, 2):
        clean = all(result.kernels[i] for i in KERNEL_IDS[arm]+KERNEL_IDS[1])
        saved = gain(rows, arm)
        relative[arm] = clean and saved >= 1
        print(NAMES[arm], "clean", clean, "wins", sum(s.rates[arm] < s.rates[1] for s in rows),
              "of", len(rows), "saved %", round(saved, 6))

    for phase in (0, 1):
        samples = [s for s in rows if s.interval == phase]
        first = [s for s in samples if s.block < 8]
        last = [s for s in samples if s.block >= 8]
        start, end = parser.mean_rates(first), parser.mean_rates(last)
        print_rates(f"Phase {phase} mean ms", parser.mean_rates(samples))
        order_check(samples)
        print_rates(f"Phase {phase} first vs last drift %",
                    [100*(b/a-1) for a, b in zip(start, end, strict=True)])
        for arm in range(3):
            drift[arm].append(abs(100*(end[arm]/start[arm]-1)))
        for arm in (0, 2):
            earlier, later = [], []
            for s in samples:
                group = earlier if s.order.index(str(arm)) < s.order.index("1") else later
                group.append(s)
            assert len(earlier) == len(later) == 24
            gains = [gain(group, arm) for group in (samples, first, last, earlier, later)]
            print_rates(NAMES[arm]+" saved % all, first, last, earlier, later", gains)
            relative[arm] &= min(gains) > 0

    rounds = [gain([s for s in rows if s.block == i], 2) for i in range(4, 12)]
    omissions = [gain([s for s in rows if s.block != i], 2) for i in range(4, 12)]
    windows = [gain([s for s in rows if start <= s.block < start+6], 2) for start in (4, 5, 6)]
    print_rates("Quartet round savings %", rounds)
    print_rates("Quartet leave-one-out extrema %", [min(omissions), max(omissions)])
    print_rates("Quartet six-round windows %", windows)
    passed = set()
    for arm in (0, 2):
        change = max(drift[1]+drift[arm])
        print(NAMES[arm], "relative", relative[arm], "max drift %", round(change, 6), "stable", change <= 2)
        if relative[arm] and change <= 2:
            passed.add(arm)
    return {arm for arm in relative if relative[arm]}, passed


def prices(results, prior):
    """Transfer mean and peak ratios per phase with a common boundary ceiling."""
    floor, draw, export = prior
    rates = [[], [], []]
    for phase in (0, 1):
        samples = []
        for result in results:
            for start in (4, 8):
                half = [s for s in result.slices if s.interval == phase and start <= s.block < start+4]
                samples.extend(interval_rates(half))
        control = max(floor[phase], max(s[1] for s in samples))
        rates[1].append(control)
        for arm in (0, 2):
            transferred = max(control*s[arm]/s[1] for s in samples)
            rates[arm].append(max(transferred, max(s[arm] for s in samples)))

    draw = max(draw, *(max(map(max, r.draw.values())) for r in results))
    export = max(export, *(max(map(max, r.export.values())) for r in results))
    return rates, draw, export


def updated_schedules(rates, draw, export):
    """Apply the measured rates to schedules published after the timing protocol."""
    from flint import ctx
    import gfn_joint_exposure as exposure

    with ctx.workprec(192), redirect_stdout(None):
        schedules = exposure.quarter.study()
        schedules.extend(("exposure", plan, fee) for plan, fee in exposure.study())
    cyclic = exposure.cyclic
    labels = {"current": "83 bits", "joint": "quarter of band 84", "exposure": "joint exposure"}
    for label, case, extra in schedules:
        if label not in labels:
            continue
        print(labels[label], "density, jobs, retries, score", case.density, case.jobs, case.retries,
              round(case.score, 15))
        old = case.price(cyclic.MIXED, cyclic.PLAIN).total+extra
        bills = [case.price(*rate, draw, export) for rate in rates]
        costs = [bill.total+extra for bill in bills]
        print_rates("Prior, dense, paired, quartet T4-years", [old, *costs])
        quartet = bills[2]
        saved = costs[1]-costs[2]
        print_rates("Quartet primary, retries, fixed, screening and selection",
                    (quartet.primary, quartet.retries, quartet.fixed, quartet.screen+extra))
        print_rates("Saved years, %, speedup, break-even slowdown %, increase vs prior",
                    (saved, 100*saved/costs[1], costs[1]/costs[2],
                     100*saved/quartet.phases, costs[2]-old))


def compare(results):
    prior = previous()
    rates, draw, export = prices(results, prior)
    print("Common draw and export ms", draw, export)
    for name, rate in zip(NAMES, rates, strict=True):
        print(name, "mixed and plain ms", *(round(t, 12) for t in rate))
    passed = {0, 2}
    for case in pricing.campaigns():
        original = case.price(*prior[0], prior[1], prior[2]).total
        costs = [case.price(*rate, draw, export).total for rate in rates]
        print("Density, score, previous T4-years", case.density, round(case.score, 12), round(original, 6))
        print_rates("Dense, paired, quartet T4-years", costs)
        for arm in (0, 2):
            print_rates(NAMES[arm]+" saved vs paired in years, %, years vs historical",
                        (costs[1]-costs[arm], 100*(1-costs[arm]/costs[1]), original-costs[arm]))
            if costs[arm] >= costs[1]:
                passed.discard(arm)
    if len(results) == 2:
        updated_schedules(rates, draw, export)
    return passed


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    cli.add_argument("four")
    cli.add_argument("--replication")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    with localcontext() as context:
        context.prec = 60
        four = parser.replay("four", args.four)
        eligible, passed = evaluate(four)
        print("Eligible for replication", [NAMES[i] for i in sorted(eligible)])
        results = [four]
        if args.replication:
            if not eligible:
                raise ValueError("first trial did not qualify for replication")
            one = parser.replay("one", args.replication)
            _, replicated = evaluate(one)
            passed &= replicated
            results.append(one)
        passed &= compare(results)
        if len(results) == 2:
            print("Passed both device and cost checks", [NAMES[i] for i in sorted(passed)])
