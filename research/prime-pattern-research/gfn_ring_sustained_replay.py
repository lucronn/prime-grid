"""Check the sustained cooperative GFN timing, device gates and matched campaign costs."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from dataclasses import replace
from decimal import Decimal, localcontext
import re

from gfn_ring_sustained_t4 import ROUNDS, WARMUP, configuration
from gfn_warp_floor_replay import Run, previous
from gfn_warp_replay import receipt_parser
from gfn_warp_soak_replay import measurements, print_rates
import gfn_warp_vector_replay as cross
from gfn_warp_vector_replay import O, P, V, Q, F


MANIFESTS = {
    "four": {"748b422f01c2d3b5dd1b9a6493314f1d930d3f7a5753eaf458c33771fe850085"},
    "one": {"0898a138c62897e070037896a4304576589ab8f06076242592727f7f7f1a254c"},
}
NAMES = ("ordinary floor", "paired", "cooperative ring")
parser = receipt_parser(configuration, MANIFESTS)
parser.KERNELS = cross.parser.KERNELS[:10] + (
    (512, 32, "4ring8pipelineILi1EEE"),
    (512, 32, "4ring8pipelineILi3EEE"),
)


def slices(record, phase, index, count, reverse):
    # Check physical order first, then map scored rounds into the shared
    # cost model's 4–6 and 7–9 half indices. Warmup rows remain below 4.
    for row in cross.cross_slices(record, phase, index, count, reverse):
        yield replace(row, cycle=index-WARMUP+4)


def resources(report):
    """Cross-check the native compiler log with the already parsed device lines."""
    pattern = (r"Function properties for _ZN(\w+)\n[^\n]*\n"
               r"[^\n]*Used (\d+) registers,[^\n]*?(\d+) bytes smem")
    native = re.findall(pattern, report["build_stderr"])
    lines = report["trial"].splitlines()[1:1+len(parser.KERNELS)]
    occupancy = []
    for (_, _, prefix), line in zip(parser.KERNELS, lines, strict=True):
        kernel, = [entry for entry in native if entry[0].startswith(prefix)]
        _, _, regs, _, shared, blocks = line.split()
        if (regs, shared) != kernel[1:]:
            raise ValueError("compiler and device disagree on "+prefix)
        occupancy.append(int(blocks))
    if occupancy[10:] != [2, 2]:
        raise ValueError("cooperative grid cannot reside")
    return occupancy


def read_run(point, report, bits, *, replay_slices=slices):
    readings = {}

    def sensor(line, index, phase):
        match = re.fullmatch(rf"SENSOR {index} {phase} ([0-9]+) ([0-9]+)", line)
        if not match:
            raise ValueError("invalid sensor order or fields")
        clock, temp = map(int, match.groups())
        if not (1 <= clock <= 3000 and 0 <= temp <= 120):
            raise ValueError("invalid SM clock or temperature")
        readings[index, phase] = clock, temp

    result = measurements(point, report, bits, reader=parser, damage=18, cycles=ROUNDS,
                          replay_slices=replay_slices, reference_blocks=4, sensor=sensor)
    assert len(readings) == 40 and len(report["trial"].splitlines()) == 689
    assert len(result.slices) == 480
    active = resources(report)
    return Run(result, active[7], min(active[5:7]), readings)


parser.measurements = read_run


def stable(run):
    worst = 0
    for phase in (0, 1):
        halves = cross.halves(run.scored(phase))
        assert all(len(group) == 36 for group in halves)
        first, last = [cross.means(group, (O, P, V, Q)) for group in halves]
        drift = [100*(b/a-1) for a, b in zip(first, last, strict=True)]
        gaps = [100*abs(row[P]-row[Q])/min(row[P], row[Q]) for row in (first, last)]
        print_rates(f"Phase {phase} drift OPVQ and control gaps %", drift+gaps)
        worst = max(worst, *map(abs, drift+gaps))
    return worst <= 2


def evaluate(run):
    for start, end in ((0, WARMUP), (WARMUP, WARMUP+3), (WARMUP+3, ROUNDS)):
        samples = [run.readings[i, phase] for i in range(start, end) for phase in (0, 1)]
        clocks, temps = zip(*samples, strict=True)
        print("Rounds", start, end-1, "MHz", min(clocks), max(clocks), "°C", min(temps), max(temps))
    rows = run.scored(0)+run.scored(1)
    assert len(rows) == 144 and sum(row.count for row in rows) == 4680
    print("O ordinary floor, P and Q paired, V cooperative ring (vector in shared output), F slice minimum")
    print_rates("Scored total ms OPVQF", [cross.total(rows, arm) for arm in range(5)])
    for phase in (0, 1):
        print_rates(f"Phase {phase} ms/step OPVQF", cross.means(run.scored(phase), range(5)))
    clean = all(run.result.kernels) and run.active >= 3 and run.column_blocks >= 2
    drift_ok = stable(run)
    nulls = [cross.relative(rows, a, b) for a, b in ((P, Q), (Q, P))]
    wins = [cross.relative(rows, V, ref) for ref in (P, Q, O)]
    faster = cross.fast_control(rows, V)
    for label, group in zip(("all", "first", "last"), (rows, *cross.halves(rows)), strict=True):
        count, gain = cross.adverse_repeats(group)
        print(label, "worst ring vs best paired wins of 24 and saved %", count, round(gain, 6))
    passed = clean and drift_ok and not any(nulls) and all(wins) and faster
    print("Resources", clean, "stable", drift_ok, "false wins", *nulls, "device pass", passed)
    return passed


def compare(runs, prior):
    fees = cross.prices(runs, prior)
    passed = cross.calibrated.campaign_costs(prior, fees, NAMES, require_best=True)
    print("Ring cheaper than both matched alternatives at both densities", V in passed)
    return V in passed


def adverse_rates(runs, rates):
    """Stress each phase using its slowest V and fastest F at every fixed part."""
    stressed = list(rates[V])
    for phase in (0, 1):
        for run in runs:
            rows = run.scored(phase)
            slow = fast = steps = 0
            for part in range(12):
                repeats = [s for s in rows if s.part == part]
                assert len(repeats) == 6 and all(s.count == 33-phase for s in repeats)
                slow += max(s.count*s.rate(V) for s in repeats)
                fast += min(s.count*s.rate(F) for s in repeats)
                steps += repeats[0].count
            stressed[phase] = max(stressed[phase], slow/steps, rates[P][phase]*slow/fast)
    return stressed


def sensitivity(runs, prior):
    from flint import ctx
    import gfn_joint_exposure as exposure

    rates, draw, export = cross.prices(runs, prior)
    stressed = adverse_rates(runs, rates)
    print_rates("Adverse mixed and plain ms", stressed)
    with ctx.workprec(192), redirect_stdout(None):
        plans = exposure.study()
    for case, extra in plans:
        earlier = case.price(exposure.cyclic.MIXED, exposure.cyclic.PLAIN).total+extra
        slower = case.price(*prior[0], prior[1], prior[2]).total+extra
        regular = case.price(*rates[V], draw, export)
        cost = regular.total+extra
        adverse = case.price(*stressed, draw, export).total+extra
        assert adverse >= cost
        print_rates(f"Density {case.density} adverse years, saved vs earlier, slower",
                    [adverse, earlier-adverse, slower-adverse])
        for label, reference in (("earlier", earlier), ("slower", slower)):
            margin = (reference-cost)/regular.phases
            adjusted = [value*(1+margin) for value in rates[V]]
            assert abs(case.price(*adjusted, draw, export).total+extra-reference) < Decimal("1e-40")
            print_rates(label+" regular saved %, speedup, uniform phase headroom %",
                        [100*(reference-cost)/reference, reference/cost, 100*margin])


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
            if not passed or args.replication == args.four:
                cli.error("replication requires a shift-four pass and a distinct receipt")
            second = parser.replay("one", args.replication)
            replicated = evaluate(second)
            replicated &= compare([first, second], prior)
            print("Replicated ring device and cost gates", replicated)
            sensitivity([first, second], prior)
