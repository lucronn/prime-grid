"""Replay the fused-carry receipts and price both screening policies offline."""

from argparse import ArgumentParser
from decimal import Decimal as D, localcontext
from json import loads
from pathlib import Path
from tempfile import TemporaryDirectory

import prime_norm_window_wheel_quarticopening as opening


queue = opening.queue
flow = opening.flow
limb = opening.limb
LONG = "2382a1eeca634eb2853078d2b0195040"
SHORT = "a97390f91621455abf4bdfe3121d076c"


def prices():
    (old, build, setup), prior, _ = opening.price_inputs()
    first = limb.verified(LONG, chain=True, emit=True)
    second = limb.verified(SHORT, emit=True)
    paired, new_build, new_setup = limb.matched_prices(first, second)
    build = max(build, new_build)
    setup = max(setup, new_setup)
    saving = min(r["limb"]-r["emit"] for r, _, _ in (first, second))
    rates = {"earlier": old["limb"], "control": paired["limb"], "fused": paired["emit"],
             "adjusted": old["limb"]-saving}
    print("Build, setup, general-field seconds per square", build, setup, old["control"])
    for name, rate in rates.items():
        sample = (dict(old, limb=rate), build, setup)
        yield name, limb.charges(sample, prior)["limb"]


def plans():
    counts = opening.totals()
    floors = opening.frontier.scores(queue.FROZEN, counts, opening.PAIRS)
    plan, scores = next((p, s) for key, p, s, _ in opening.plans(counts, floors) if key == (54, 55))
    reduced = opening.frontier.shift(1, opening.PAIRS)
    other = opening.frontier.scores(reduced, counts, opening.PAIRS)
    assert all(a >= b >= c for a, b, c in zip(other, scores, floors, strict=True))
    for name, schedule, values in (("54/55", plan, scores), ("one bit", reduced, other)):
        print(name, "slots, three scores", sum(row[2] for row in schedule),
              *(round(x, 12) for x in values))
    return plan, reduced


def peak_time(plan, charge, mask, calls, samples):
    """Charge full setup in addition to the slowest sampled call or suffix."""
    counts, generation, squares = opening.services(plan)
    stages = [g*flow.TICKS+fee for g, fee in zip(generation, flow.fees(mask, counts), strict=True)]
    for (left, right), amount in calls.items():
        peak = max(max(samples[i, right]) for i in range(left, right+1))
        stages[left] += amount*(queue.SETUP+peak)*flow.TICKS
    cpu = gpu = 0
    rate, fixed, slot = charge
    for stage, work in zip(stages, squares, strict=True):
        cpu += stage
        gpu = max(cpu, gpu)+work*rate
    serial = (fixed+slot*sum(row[2] for row in plan))*flow.SECOND
    return D(cpu)/flow.YEAR, (gpu+serial)/flow.YEAR


def measure(plan, schedules):
    depths = [row[0] for row in plan]
    used = set()
    for seed in (*queue.SEEDS, 20261220681, 20261220682, 20261221410, 20261222410):
        used.update(queue.even.draw(queue.DEPTHS, seed))
    for seed in (*range(20261220560, 20261220576), *range(20261220601, 20261220665)):
        used.update(queue.even.draw((56, 60), seed))
    for seed in (20261220683, 20261220684):
        used.update(queue.even.draw([k-1 for k in queue.DEPTHS], seed))
    for seed in (20261223410, 20261224410):
        used.update(queue.even.draw(depths, seed))
    layouts = [(), (0, 1), (0, 2, 4, 6), (1, 3, 5)]
    with TemporaryDirectory(prefix="quartic-emit-") as folder:
        samples = queue.layout_samples(Path(folder), layouts, depths, (20261220761, 20261220762), used)
    needed = {(i, right) for _, _, calls in schedules.values()
              for left, right in calls for i in range(left, right+1)}
    assert needed <= samples.keys()
    fractions = []
    for (i, j), row in sorted(samples.items()):
        assert len(row) >= 48 and len(row) % 48 == 0
        budget = queue.SETUP+queue.CLOCK*sum(queue.WIDTH[i:j+1])
        fractions.extend(t/budget for t in row)
        print("Span, visits, peak ns, overruns", i+1, j+1, len(row), max(row), sum(t > budget for t in row))
    print("Needed, tested, visits, peak fraction, misses", len(needed), len(samples),
          len(fractions), round(max(fractions), 6), sum(f > 1 for f in fractions))
    elapsed = {}
    for name, schedule in schedules.items():
        host, years = peak_time(plan, *schedule, samples)
        print("Peaks plus setup, CPU and elapsed", name, round(host, 5), round(years, 5))
        elapsed[name] = years
    print("Sample coverage, direction retained", max(fractions) <= 1, elapsed["fused"] < elapsed["control"])


def recovery(shared, separate, reduced, charge):
    # Stress price only. CHECKS also includes both full reference chains.
    durations = []
    for attempt in (LONG, SHORT):
        report = loads((queue.cost.ARCHIVE/attempt/"report.json").read_bytes())
        checks = [line.split()[1] for line in report["trial"].splitlines() if line.startswith("CHECKS ")]
        assert len(checks) == 1 and "RECOVERY 1 0 0 0" in report["trial"].splitlines()
        durations.append(D(checks[0]))
    price = max(durations)
    print("Stress seconds for one extra replay", price)
    for name, years, squares in (("shared", shared["fused"][0], shared["fused"][6]),
                                ("one bit", separate[0], separate[4])):
        # Charge every extra second at the end, even if a release could absorb it.
        for ref in ("earlier", "control"):
            target = shared[ref][0]
            extra = (target-years)*limb.YEAR/squares
            assert extra > 0
            if name == "one bit":
                # Check that the first release still binds at the crossover.
                slower = (charge[0]+extra, *charge[1:])
                assert abs(queue.cost.forward(reduced, queue.CLOCK, slower)-target) < D("1e-24")
            print(name, "vs", ref, "break-even extra ms, squares/replay", round(extra*1000, 9),
                  round(price/extra, 3))
        for interval in (100_000, 10_000):
            print(name, "stress interval, years", interval, round(years+squares*price/interval/limb.YEAR, 5))


def main(physical):
    plan, reduced = plans()
    charges = dict(prices())
    times, _ = opening.frontier.shared_times(queue.CLOCK)
    shared, separate, schedules = {}, {}, {}
    for name, charge in charges.items():
        rate, fixed, slot = charge
        old = queue.elapsed(times, charge)[1]
        single = queue.cost.calendar(reduced, queue.CLOCK, charge)
        assert abs(single[0]-queue.cost.forward(reduced, queue.CLOCK, charge)) < D("1e-24")
        ticks = (round(rate*flow.SECOND), fixed, slot)
        result = opening.quote(plan, queue.CLOCK, ticks)
        years, cpu, mask, _, _, slots, squares, calls = result
        shared[name] = result
        separate[name] = single
        schedules[name] = ticks, mask, calls
        print("Arm, ms, original 64, one bit, shared, shared CPU, mask", name,
              round(rate*1000, 9), *(round(y, 5) for y in (old, single[0], years, cpu)), mask)
        if name == "fused":
            primary = D(squares)*ticks[0]/flow.YEAR
            other = (fixed+slots*slot)/limb.YEAR
            print("Shared squares, primary, other, delay", squares, round(primary, 5),
                  round(other, 5), round(years-primary-other, 5))
            print("One bit squares, primary, other, delay, CPU", single[4], round(single[2], 5),
                  round(single[3], 5), round(single[0]-single[2]-single[3], 5), round(single[1], 5))
    for ref in ("earlier", "control"):
        base = shared[ref][0]
        for name, years in (("one bit", separate["fused"][0]), ("shared", shared["fused"][0])):
            print(name, "vs", ref, "years saved, %, speedup", round(base-years, 5),
                  round(100*(1-years/base), 6), round(base/years, 7))
    recovery(shared, separate["fused"], reduced, charges["fused"])
    if physical:
        measure(plan, schedules)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--measure", action="store_true", help="compile and time the CPU partitions")
    with localcontext() as context:
        context.prec = 60
        main(parser.parse_args().measure)
