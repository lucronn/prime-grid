"""Verify the fixed-index GFN timing bundles and replay their paid workload model."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import localcontext
from io import StringIO
import re

from gfn_fixed_interval_t4 import configuration
from gfn_floor_interval_replay import replay, require_independent, resources
import gfn_ring_interval_replay as interval
import gfn_ring_sustained_replay as sustained
from gfn_warp_replay import receipt_parser
from gfn_warp_soak_replay import measurements


MANIFESTS = {
    "one": {"b9c9f74f92f3079c8ef3214c865a9259f5d41cca905c21ea58adf3a9b35b359c"},
    "four": {"892199b68298c1908a1b12efa5c28de930ea58da013ee87e4166b130e2bd4e66"},
}
parser = receipt_parser(configuration, MANIFESTS)
parser.KERNELS = sustained.parser.KERNELS + ((256, 17, "14pair_transform12fixed_detail6middleE"),)


def read_run(point, report, bits, *, reader=parser):
    samples = {}

    def sensor(line, index, phase):
        reading = re.fullmatch(rf"SENSOR {index} {phase} ([0-9]+) ([0-9]+)", line)
        if reading is None:
            raise ValueError("incorrect sensor order")
        clock, temperature = map(int, reading.groups())
        if not 1 <= clock <= 3000 or not 0 <= temperature <= 120:
            raise ValueError("invalid sensor reading")
        samples[index, phase] = clock, temperature

    result = measurements(point, report, bits, reader=reader, damage=18, cycles=interval.ROUNDS,
                          replay_slices=interval.interval, reference_blocks=4, sensor=sensor,
                          full_intervals=True)
    count = len(reader.KERNELS)
    assert count in (13, 17) and len(result.kernels) == count
    assert len(samples) == len(result.slices) == 24
    assert len(report["trial"].splitlines()) == 173+count
    active = resources(report, reader)
    if count == 17 and active[15:17] != [2, 2]:
        raise ValueError("insufficient revised cooperative residency")
    for start, end in ((0, 4), (4, 8), (8, 12)):
        clocks, temps = zip(*(samples[i, phase] for i in range(start, end) for phase in (0, 1)))
        print("Rounds", start, end-1, "MHz", min(clocks), max(clocks), "C", min(temps), max(temps))
    revised_middle = 12 if count == 13 else 14
    columns = active[5:7]+active[12:revised_middle]
    return sustained.Run(result, min(active[7], active[revised_middle]), min(columns), samples)


parser.measurements = read_run


def compare(runs, label="Fixed middle"):
    output = StringIO()
    with redirect_stdout(output):
        passed = interval.compare(runs)
    print(output.getvalue().replace("Split mixed", label+" mixed"), end="")
    return passed


def main(reader, label, description):
    if not __debug__:
        raise RuntimeError("enable receipt checks")
    cli = ArgumentParser(description=description, allow_abbrev=False)
    cli.add_argument("one")
    cli.add_argument("--replication")
    args = cli.parse_args()
    with localcontext() as context:
        context.prec = 60
        print("O original ring, V", label)
        first, original = replay("one", args.one, reader)
        passed = interval.evaluate(first)
        passed &= compare([first], label)
        print("Shift one qualifies for replication", passed)
        if args.replication:
            if not passed or args.replication == args.one:
                cli.error("replication requires a first pass and distinct receipt")
            second, replica = replay("four", args.replication, reader)
            require_independent(original, replica)
            replicated = interval.evaluate(second)
            replicated &= compare([second], label)
            replicated &= compare([first, second], label)
            print("Replicated timing and price gates pending independent audit", replicated)


if __name__ == "__main__":
    main(parser, "Fixed middle", __doc__)
