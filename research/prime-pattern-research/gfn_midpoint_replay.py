"""Verify sustained T4 midpoint trials and price the two rings against paired controls."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal, localcontext
from io import StringIO
import re

from gfn_midpoint_t4 import ROUNDS, WARMUP, configuration
import gfn_ring_sustained_replay as sustained
from gfn_warp_floor_replay import Run, previous
from gfn_warp_replay import receipt_parser
from gfn_warp_soak_replay import measurements, print_rates
import gfn_warp_vector_replay as cross
from gfn_warp_vector_replay import O, V


MANIFESTS = {
    "four": {"bd95ebf9137074d5b978f9fbc0d6d8aba2e403ea3ae82139d53054a292cb5c6b"},
    "one": {"432273d2c806f71028865cc9bd4d94fd18514c689229359eae3a9495cc4963d8"},
}
NAMES = ("original ring", "paired", "compressed ring")
PHASE_TARGET = Decimal("0.841")
parser = receipt_parser(configuration, MANIFESTS)
parser.KERNELS = sustained.parser.KERNELS + (
    (512, 32, "10short_ring8pipelineILi1EEE"),
    (512, 32, "10short_ring8pipelineILi3EEE"),
    (256, 12, "11short_carry5carryILb1ELi1E"),
    (256, 12, "11short_carry5carryILb1ELi3E"),
)


def resources(report):
    """Check the original twelve kernels and the four compact implementations."""
    active = sustained.resources(report)
    lines = report["trial"].splitlines()[1:1+len(parser.KERNELS)]
    for index in range(len(active), len(parser.KERNELS)):
        _, _, prefix = parser.KERNELS[index]
        pattern = (r"Function properties for _ZN"+prefix+r"\w*\n[^\n]*\n"
                   r"[^\n]*Used (\d+) registers,[^\n]*?(\d+) bytes smem")
        native, = re.findall(pattern, report["build_stderr"])
        _, _, regs, _, shared, blocks = lines[index].split()
        if (regs, shared) != native:
            raise ValueError("compiler and device disagree on "+prefix)
        active.append(int(blocks))
    if active[12:14] != [2, 2] or min(active[14:]) < 2:
        raise ValueError("insufficient compact ring or carry occupancy")
    return active


def read_run(point, report, bits):
    readings = {}

    def sensor(line, index, phase):
        match = re.fullmatch(rf"SENSOR {index} {phase} ([0-9]+) ([0-9]+)", line)
        if not match:
            raise ValueError("invalid sensor order or fields")
        clock, temp = map(int, match.groups())
        if not (1 <= clock <= 3000 and 0 <= temp <= 120):
            raise ValueError("invalid SM clock or temperature")
        readings[index, phase] = clock, temp

    # The common slice reader checks the physical order before mapping rounds
    # 14–16 and 17–19 to the half indices used by the original cost model.
    assert (ROUNDS, WARMUP) == (sustained.ROUNDS, sustained.WARMUP) == (20, 14)
    result = measurements(point, report, bits, reader=parser, damage=18, cycles=ROUNDS,
                          replay_slices=sustained.slices, reference_blocks=4, sensor=sensor)
    assert len(readings) == 40 and len(report["trial"].splitlines()) == 693
    assert len(result.slices) == 480 and len(result.kernels) == 16
    active = resources(report)
    return Run(result, active[7], min(active[5:7]), readings)


parser.measurements = read_run


def evaluate(run):
    """Keep all sustained gates and require a gain over the original ring in each phase."""
    output = StringIO()
    with redirect_stdout(output):
        passed = sustained.evaluate(run)
    log = output.getvalue().replace("O ordinary floor", "O original ring")
    log = log.replace("V cooperative ring", "V compressed ring")
    print(log.replace("device pass", "sustained gates"), end="")
    gains = [cross.saving(run.scored(phase), V, O) for phase in (0, 1)]
    print_rates("Compressed vs original ring, mixed and plain saved %", gains)
    passed &= min(gains) > PHASE_TARGET
    print("Midpoint device pass", passed)
    return passed


def compare(runs, prior):
    fees = cross.prices(runs, prior)
    passed = cross.calibrated.campaign_costs(prior, fees, NAMES, require_best=True)
    sustained.sensitivity(runs, prior)
    print("Compressed ring cheaper than both matched controls at both densities", V in passed)
    return V in passed


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable receipt checks")
    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    cli.add_argument("four")
    cli.add_argument("--replication")
    args = cli.parse_args()
    with localcontext() as context:
        context.prec = 60
        prior = previous()
        first = parser.replay("four", args.four)
        passed = evaluate(first)
        passed &= compare([first], prior)
        print("Shift four qualifies for replication", passed)
        if args.replication:
            if not passed or args.four == args.replication:
                cli.error("replication requires a shift-four pass and a distinct receipt")
            second = parser.replay("one", args.replication)
            replicated = evaluate(second)
            replicated &= compare([first, second], prior)
            print("Replicated midpoint device and cost gates", replicated)
