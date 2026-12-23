"""Replay the later GFN block, its native clock samples and matched search prices."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from dataclasses import dataclass, replace
from decimal import localcontext
import re

import gfn_warp_vector_replay as cross
from gfn_warp_floor_t4 import configuration
from gfn_warp_replay import receipt_parser
from gfn_warp_soak_replay import measurements, print_rates
from gfn_warp_vector_replay import O, P, V, Q, F, calibrated


MANIFESTS = {
    "four": {"22fd9a7ae02db901f9318350894f6dd1e40412098755de526fb4003562cbf7c3"},
    "one": {"2a09daad0339dd4f2cc93b59ee5714331ff664e493d9e86eafaa83e3f5b245ec"},
}
PREVIOUS = {"four": "93d27d24615445acac430a87c07712ba", "one": "b8efff39ce9f482da4d28155730172a6"}
NAMES = ("rounded octet", "paired", "floor octet")
parser = receipt_parser(configuration, MANIFESTS)
parser.KERNELS = cross.parser.KERNELS[:10] + tuple(
    (size, kib, symbol.replace("10oct_detail", "12floor_detail"))
    for size, kib, symbol in cross.parser.KERNELS[5:8]
)


@dataclass(frozen=True)
class Run(cross.Run):
    column_blocks: int
    readings: dict


def slices(record, phase, index, count, reverse):
    # Check the row with the physical round index. Align just the scored
    # windows with the existing 4–6 and 7–9 partition after parsing.
    for row in cross.cross_slices(record, phase, index, count, reverse):
        yield replace(row, cycle=index-4)


def read_run(point, report, bits):
    readings = {}

    def sensor(line, index, phase):
        match = re.fullmatch(rf"SENSOR {index} {phase} ([0-9]+) ([0-9]+)", line)
        if not match:
            raise ValueError("missing or malformed device sample")
        clock, temp = map(int, match.groups())
        if not (1 <= clock <= 3000 and 0 <= temp <= 120):
            raise ValueError("invalid clock or temperature")
        readings[index, phase] = clock, temp

    result = measurements(point, report, bits, reader=parser, damage=18, cycles=14,
                          replay_slices=slices, reference_blocks=3, sensor=sensor)
    lines = report["trial"].splitlines()
    assert len(readings) == 28 and len(lines) == 494
    # kernel_status has checked the order, identifiers and physical limits.
    active = [int(line.split()[-1]) for line in lines[1:14]]
    return Run(result, min(active[7], active[12]), min(active[10:12]), readings)


parser.measurements = read_run


def sensors(run):
    for label, cycles in (("warmup", range(8)), ("first", range(8, 11)), ("last", range(11, 14))):
        samples = [run.readings[i, phase] for i in cycles for phase in (0, 1)]
        clocks, temperatures = zip(*samples, strict=True)
        print(label, "MHz", min(clocks), max(clocks), "degrees C", min(temperatures), max(temperatures))


def evaluate(run):
    sensors(run)
    rows = run.scored(0)+run.scored(1)
    assert len(rows) == 144 and sum(s.count for s in rows) == 4680
    print_rates("Scored O P V Q F ms", [cross.total(rows, arm) for arm in range(5)])
    assert len(run.result.kernels) == 13
    resources = all(run.result.kernels) and run.active >= 3 and run.column_blocks >= 2
    stable = cross.stable(run)
    for phase in (0, 1):
        first, last = cross.halves(run.scored(phase))
        change = 100*(cross.total(last, O)/cross.total(first, O)-1)
        print("Phase", phase, "O drift %", round(change, 6))
        stable &= abs(change) <= 2
    nulls = [cross.relative(rows, a, b) for a, b in ((P, Q), (Q, P))]
    wins = [cross.relative(rows, V, other) for other in (O, P, Q)]
    faster = cross.fast_control(rows, V)
    cross.fast_control(rows, O)
    print("V faster than O slices", sum(s.rate(V) < s.rate(O) for s in rows))
    print("Resource pass", resources, "stable", stable, "null wins", *nulls)
    return resources and stable and not any(nulls) and all(wins) and faster


def previous():
    with redirect_stdout(None):
        old = [cross.parser.replay(point, token) for point, token in PREVIOUS.items()]
        rates, draw, export = cross.prices(old, calibrated.previous())
    return rates[P], draw, export


def compare(runs, prior):
    fees = cross.prices(runs, prior)
    passed = calibrated.campaign_costs(prior, fees, NAMES, require_best=True)
    print("Floor cheaper than both alternatives at both densities", V in passed)
    return V in passed


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    cli.add_argument("four")
    cli.add_argument("--replication")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    with localcontext() as context:
        context.prec = 60
        prior = previous()
        first = parser.replay("four", args.four)
        passed = evaluate(first)
        passed &= compare([first], prior)
        print("Shift four qualifies for replication", passed)
        if args.replication:
            if not passed or args.four == args.replication:
                cli.error("replication requires a shift-four pass and a distinct allocation")
            second = parser.replay("one", args.replication)
            passed = evaluate(second)
            passed &= compare([first, second], prior)
            print("Replicated floor device and cost gates", passed)
