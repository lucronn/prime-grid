"""Verify matched T4 two-slot ring receipts, sustained timing and campaign costs offline."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal, localcontext
from io import StringIO
import json
import re

from gfn_ring_duplex_t4 import ROUNDS, WARMUP, configuration
import gfn_ring_sustained_replay as sustained
from gfn_warp_floor_replay import Run, previous
from gfn_warp_replay import receipt_parser
from gfn_warp_soak_replay import measurements, print_rates
import gfn_warp_vector_replay as cross
from gfn_warp_vector_replay import O, V


MANIFESTS = {
    "four": {"9826ed390df878530b3ed48e32c0434ba394ba275d3dff7bd3c369bfb4aee269"},
    "one": {"509366cfd92743e18b7dee84626ffc7810a62bcf53298a92849c852d0fed6b3c"},
}
NAMES = ("original ring", "paired", "duplex ring")
PHASE_TARGET = Decimal("0.841")
parser = receipt_parser(configuration, MANIFESTS)
# The last two device rows include the 64 KiB dynamic allocation. PTXAS
# reports only the static part, which must be zero for those two kernels.
parser.KERNELS = sustained.parser.KERNELS + (
    (1024, 64, "6duplex8pipelineILi1EEE"),
    (1024, 64, "6duplex8pipelineILi3EEE"),
)


def resources(report):
    """Match the twelve existing kernels and both dynamic-shared pipelines."""
    active = sustained.resources(report)
    lines = report["trial"].splitlines()[1:1+len(parser.KERNELS)]
    for index in range(len(active), len(parser.KERNELS)):
        _, _, prefix = parser.KERNELS[index]
        pattern = (rf"Function properties for _ZN{prefix}\w*\n[^\n]*\n"
                   r"[^\n]*Used (\d+) registers,([^\n]*)")
        (native_regs, usage), = re.findall(pattern, report["build_stderr"])
        if "smem" in usage and re.findall(r"(\d+) bytes smem\b", usage) != ["0"]:
            raise ValueError("unexpected static shared memory for "+prefix)
        _, _, regs, local, shared, blocks = lines[index].split()
        if regs != native_regs or not 0 < int(regs) <= 64:
            raise ValueError("invalid duplex register usage for "+prefix)
        if (local, shared, blocks) != ("0", "65536", "1"):
            raise ValueError("invalid duplex memory or occupancy for "+prefix)
        active.append(int(blocks))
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

    # The shared slice reader validates physical order before remapping
    # rounds 14–16 and 17–19 into the two scored halves.
    assert (ROUNDS, WARMUP) == (sustained.ROUNDS, sustained.WARMUP) == (20, 14)
    result = measurements(point, report, bits, reader=parser, damage=18, cycles=ROUNDS,
                          replay_slices=sustained.slices, reference_blocks=4, sensor=sensor)
    assert len(readings) == 40 and len(report["trial"].splitlines()) == 691
    assert len(result.slices) == 480 and len(result.kernels) == 14
    active = resources(report)
    return Run(result, active[7], min(active[5:7]), readings)


parser.measurements = read_run


def positions(run):
    """Compare the two signed arms on the same parts and in the same execution slots."""
    for phase in (0, 1):
        rows = run.scored(phase)
        for first in (4, 6):
            window = [s for s in rows if first <= s.cycle < first+4]
            slot_gains = []
            for slot in range(4):
                original = [s for s in window if s.order[slot] == str(O)]
                duplex = [s for s in window if s.order[slot] == str(V)]
                for arm in (original, duplex):
                    assert sorted(s.part for s in arm) == list(range(12))
                slot_gains.append(100*(1-cross.total(duplex, V)/cross.total(original, O)))
            by_part = [cross.saving([s for s in window if s.part == part], V, O)
                       for part in range(12)]
            physical = first+WARMUP-4
            print_rates(f"Phase {phase} rounds {physical}–{physical+3} position savings %", slot_gains)
            print("Part wins, minimum and maximum %", sum(gain > 0 for gain in by_part),
                  round(min(by_part), 6), round(max(by_part), 6))


def evaluate(run):
    """Keep the original sustained gates, then check both phase savings against O."""
    output = StringIO()
    with redirect_stdout(output):
        passed = sustained.evaluate(run)
    log = output.getvalue().replace("O ordinary floor", "O original ring")
    log = log.replace("V cooperative ring", "V duplex ring").replace("vector vs F", "duplex vs F")
    print(log.replace("device pass", "sustained gates"), end="")
    gains = [cross.saving(run.scored(phase), V, O) for phase in (0, 1)]
    print_rates("Duplex vs original ring, mixed and plain saved %", gains)
    print("Duplex faster than original on scored slices",
          sum(s.rate(V) < s.rate(O) for phase in (0, 1) for s in run.scored(phase)))
    positions(run)
    passed &= min(gains) > PHASE_TARGET
    print("Duplex device pass", passed)
    return passed


def compare(runs, prior):
    """Gate on both matched controls at both densities. Report historical margins separately."""
    fees = cross.prices(runs, prior)
    passed = cross.calibrated.campaign_costs(prior, fees, NAMES, require_best=True)
    sustained.sensitivity(runs, prior)
    print("Duplex cheaper than both matched controls at both densities", V in passed)
    return V in passed


def replay(point, attempt):
    run = parser.replay(point, attempt)
    folder = parser.RACE/("cuda-"+configuration(point).name)/attempt
    receipt, = json.loads((folder/"budget.json").read_bytes())["history"]
    if receipt["attempt"] != attempt:
        raise ValueError("unexpected receipt ID")
    return run, receipt


def require_independent(first, second):
    for key in ("attempt", "endpoint", "notebook", "report_sha256"):
        if any(not isinstance(r.get(key), str) or not r[key].strip() for r in (first, second)):
            raise ValueError("missing replication identifier "+key)
        if first[key] == second[key]:
            raise ValueError("replication reused "+key)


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
        first, receipt = replay("four", args.four)
        passed = evaluate(first)
        passed &= compare([first], prior)
        print("Shift four qualifies for replication", passed)
        if args.replication:
            if not passed or args.four == args.replication:
                cli.error("replication requires a shift-four pass and a distinct receipt")
            second, replica = replay("one", args.replication)
            require_independent(receipt, replica)
            replicated = evaluate(second)
            replicated &= compare([first, second], prior)
            print("Replicated duplex device and cost gates", replicated)
