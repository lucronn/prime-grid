"""Verify parity-assisted GFN interval receipts and charge the measured input bridge."""

from argparse import ArgumentParser
from dataclasses import dataclass
from decimal import Decimal, localcontext
import re

from gfn_floor_interval_replay import replay, require_independent, resources
import gfn_ring_interval_replay as interval
import gfn_ring_sustained_replay as sustained
from gfn_skip_interval_t4 import configuration
from gfn_warp_replay import receipt_parser
from gfn_warp_soak_replay import measurements, print_rates


MANIFESTS = {
    "one": {"3e3a053ebd307dc626df04a5f83fddcef706c946f7494248f4620e04e12c2f82"},
    "four": {"e46e75331c1baa9d714097428c2b28436d461528f1755dc1e75a823f3047d245"},
}
parser = receipt_parser(configuration, MANIFESTS)
parser.KERNELS = sustained.parser.KERNELS + (
    (512, 32, "14skip_transform6detail7columnsILb0E"),
    (512, 32, "14skip_transform6detail7columnsILb1E"),
    (256, 17, "14skip_transform6detail6middleE"),
    (256, 16, "10skip_carry5carryILb1ELi1E"),
    (256, 16, "10skip_carry5carryILb1ELi3E"),
    (512, 32, "9skip_ring8pipelineILi1EEE"),
    (512, 32, "9skip_ring8pipelineILi3EEE"),
)


@dataclass(frozen=True)
class Run(sustained.Run):
    bridge: tuple[Decimal, Decimal]


def read_run(point, report, bits, *, reader=parser):
    """Check the two extra start conversions before replaying the common schedule."""
    lines = report["trial"].splitlines()
    if len(lines) != 194:
        raise ValueError("wrong parity interval transcript length")
    first_block = next((i for i, line in enumerate(lines) if line.startswith("BLOCK ")), 0)
    if first_block < 3 or not lines[first_block-3].startswith("EXPORT 1 -1 "):
        raise ValueError("missing prepared phase before input conversion")
    bridge = []
    for phase in (0, 1):
        match = re.fullmatch(rf"BRIDGE {phase} ([0-9]+\.[0-9]{{7}})", lines[first_block-2+phase])
        if not match:
            raise ValueError("incorrect input conversion order or timing")
        bridge.append(reader.positive(match[1]))

    # The common checker totals all its timed calls against the remaining wall time.
    del lines[first_block-2:first_block]
    remaining = reader.positive(str(report["trial_seconds"])) - sum(bridge)/1000
    body = dict(report, trial="\n".join(lines), trial_seconds=remaining)
    readings = {}

    def sensor(line, index, phase):
        match = re.fullmatch(rf"SENSOR {index} {phase} ([0-9]+) ([0-9]+)", line)
        if not match:
            raise ValueError("incorrect sensor order")
        clock, temperature = map(int, match.groups())
        if not 1 <= clock <= 3000 or not 0 <= temperature <= 120:
            raise ValueError("invalid device reading")
        readings[index, phase] = clock, temperature

    result = measurements(point, body, bits, reader=reader, damage=20, cycles=interval.ROUNDS,
                          replay_slices=interval.interval, reference_blocks=4, sensor=sensor,
                          full_intervals=True)
    assert len(readings) == len(result.slices) == 24 and len(result.kernels) == 19
    active = resources(report, reader)
    if active[17:19] != [2, 2]:
        raise ValueError("insufficient parity ring residency")
    for start, end in ((0, 4), (4, 8), (8, 12)):
        samples = [readings[i, phase] for i in range(start, end) for phase in (0, 1)]
        clocks, temps = zip(*samples, strict=True)
        print("Rounds", start, end-1, "MHz", min(clocks), max(clocks), "C", min(temps), max(temps))
    print_rates("Input conversions ms, mixed and plain", bridge)
    return Run(result, min(active[7], active[14]), min(active[5:7]+active[12:14]),
               readings, tuple(bridge))


parser.measurements = read_run


def compare(runs):
    """Price the largest measured bridge in addition to the pooled preparation fee."""
    original, revised, adverse, draw, export = interval.price_rates(runs)
    bridge = max(max(run.bridge) for run in runs)
    prices = interval.cost.prices
    frozen = prices(*interval.cost.REFERENCE)
    matched = prices(*original, draw, export)
    proposed = prices(*revised, draw+bridge, export)
    stress = prices(*adverse, draw+bridge, export)
    print_rates("Draw with refresh, conversion, export ms", (draw, bridge, export))
    print_rates("Frozen totals in T4-years", frozen)
    for label, rates, totals in (("Original", original, matched), ("Parity", revised, proposed),
                                 ("Adverse", adverse, stress)):
        print_rates(label+" mixed and plain ms, nominal and .99 T4-years", (*rates, *totals))
    for baseline, new in zip(frozen, proposed, strict=True):
        print_rates("Projected years saved, %, speedup",
                    (baseline-new, interval.gain(baseline, new), baseline/new))
    passed = all(v < min(o, f) for v, o, f in zip(proposed, matched, frozen, strict=True))
    print("Both prices below matched original and frozen", passed)
    return passed


def main(reader=parser, description=__doc__):
    if not __debug__:
        raise RuntimeError("enable receipt checks")
    cli = ArgumentParser(description=description, allow_abbrev=False)
    cli.add_argument("one")
    cli.add_argument("--replication")
    args = cli.parse_args()
    with localcontext() as context:
        context.prec = 60
        first, original = replay("one", args.one, reader)
        passed = interval.evaluate(first)
        passed &= compare([first])
        print("Shift one qualifies for replication", passed)
        if args.replication:
            if not passed or args.replication == args.one:
                cli.error("replication requires a first pass and a distinct receipt")
            second, replica = replay("four", args.replication, reader)
            require_independent(original, replica)
            replicated = interval.evaluate(second)
            replicated &= compare([second])
            replicated &= compare([first, second])
            print("Replicated timing and price gates pending independent audit", replicated)


if __name__ == "__main__":
    main()
