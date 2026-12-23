"""Replay split, cooperative and paired GFN receipt(s) and price a matched campaign."""

from argparse import ArgumentParser
from decimal import Decimal as D, localcontext
import re

import gfn_ring_campaign_cost as cost
from gfn_ring_campaign_t4 import configuration
import gfn_ring_sustained_replay as sustained
from gfn_warp_replay import receipt_parser
from gfn_warp_soak_replay import measurements, print_rates
from gfn_warp_vector_replay import O, P, V, Q, F
import gfn_warp_vector_replay as cross


MANIFESTS = {
    "four": {"740d281f45a26d0b378754b74c0e6fbaffdd9da9f433a7babaf086ad97e0a491"},
    "one": {"05da51032c13172f03e7f24b05251a43291a78e4e5687724a61908fecf28f6d4"},
}
EARLIER = (D("112353.622917"), D("113470.930130"))
parser = receipt_parser(configuration, MANIFESTS)


def kernel_status(lines, log):
    """The split uses dynamic shared memory, absent from static ptxas counts."""
    clean = sustained.parser.kernel_status(lines, log)
    for mult in (1, 3):
        prefix = f"_ZN5split8pipelineILi{mult}EEE"
        pattern = (r"Function properties for "+prefix+r"\w*\s*\n"
                   r"\s*(\d+) bytes stack frame, (\d+) bytes spill stores, (\d+) bytes spill loads\n"
                   r"[^\n]*Used (\d+) registers,([^\n]*)")
        (stack, stores, loads, registers, rest), = re.findall(pattern, log)
        assert stack == stores == loads == "0" and 0 < int(registers) <= 64
        assert re.findall(r"(\d+) bytes smem\b", rest) in ([], ["0"])
        line = next(lines)
        assert line == f"SPLIT {mult} 75 {registers} 0 0 1024 1 65536"
        print(line, "stack and spills", stack, stores, loads)
    return (*clean, True, True)


def read_run(point, report, bits):
    readings = {}

    def sensor(line, index, phase):
        match = re.fullmatch(rf"SENSOR {index} {phase} ([0-9]+) ([0-9]+)", line)
        if not match:
            raise ValueError("invalid sensor order or fields")
        clock, temp = map(int, match.groups())
        assert 1 <= clock <= 3000 and 0 <= temp <= 120
        readings[index, phase] = clock, temp

    result = measurements(point, report, bits, reader=parser, damage=18, cycles=sustained.ROUNDS,
                          replay_slices=sustained.slices, reference_blocks=4, sensor=sensor)
    assert len(readings) == 40 and len(report["trial"].splitlines()) == 691
    assert len(result.slices) == 480 and len(result.kernels) == 14
    active = sustained.resources(report)
    return sustained.Run(result, active[7], min(active[5:7]), readings)


parser.kernel_status = kernel_status
parser.measurements = read_run


def positions(rows):
    """Pair the same phase and part across each pair of reversed launch orders."""
    assert len(rows) == 72
    repeats = {(row.cycle, row.part): row for row in rows}
    assert len(repeats) == len(rows)
    matched = [[] for _ in range(4)]
    for row in rows:
        other = repeats[row.cycle ^ 1, row.part]
        slot = row.order.index(str(V))
        assert row.order == other.order[::-1] and other.order[slot] == str(O)
        assert row.count == other.count and row.phase == other.phase
        matched[slot].append((row, other))

    def saving(pairs):
        split, ring = zip(*pairs, strict=True)
        return 100*(1-cross.total(split, V)/cross.total(ring, O))

    assert all(len(group) == 18 for group in matched)
    last = [pair for pair in matched[0] if pair[0].cycle >= 8]
    assert len(last) == 6
    return [saving(group) for group in matched]+[saving(last)]


def evaluate(run):
    rows = run.scored(0)+run.scored(1)
    assert len(rows) == 144 and sum(row.count for row in rows) == 4680
    print("O original ring, P and Q paired, V split (vector), F faster paired per slice")
    print_rates("Scored total ms OPVQF", [cross.total(rows, arm) for arm in range(5)])
    print("V wins vs O", sum(row.rate(V) < row.rate(O) for row in rows), "of", len(rows))
    passed = all(run.result.kernels) and run.active >= 3 and run.column_blocks >= 2
    for start, end in ((0, 14), (14, 17), (17, 20)):
        samples = [run.readings[i, phase] for i in range(start, end) for phase in (0, 1)]
        clocks, temps = zip(*samples, strict=True)
        print("Rounds", start, end-1, "MHz", min(clocks), max(clocks), "°C", min(temps), max(temps))
    for phase in (0, 1):
        group = run.scored(phase)
        print_rates(f"Phase {phase} ms/step OPVQF", cross.means(group, range(5)))
        gains = positions(group)
        print_rates(f"Phase {phase} matched gains slots 1–4 and last pair slot 1 %", gains)
        passed &= min(gains) > 0
    passed &= sustained.stable(run)
    for arm, ref in ((P, Q), (Q, P)):
        passed &= not cross.relative(rows, arm, ref)
    for ref in (O, P, Q):
        passed &= cross.relative(rows, V, ref)
    passed &= cross.fast_control(rows, V)
    print("Device pass", passed)
    return passed


def compare(runs, prior):
    rates, draw, export = cross.prices(runs, prior)
    print("Draw and export ms", draw, export)
    totals = []
    for name, pair in zip(("original ring", "paired", "split"), rates, strict=True):
        prices = cost.prices(*pair, draw, export)
        print_rates(name+" mixed ms, plain ms, T4-years at both densities", [*pair, *prices])
        totals.append(prices)
    adverse = sustained.adverse_rates(runs, rates)
    stress = cost.prices(*adverse, draw, export)
    print_rates("Adverse split mixed ms, plain ms and T4-years", [*adverse, *stress])
    reference = cost.reference_rates()
    frozen = cost.prices(*reference)
    # Independent sensitivity to the original ring as a second rate reference.
    slot_rates = []
    for phase in (0, 1):
        gain = min(min(positions(run.scored(phase))) for run in runs)
        anchor = max(reference[phase], rates[O][phase])
        slot_rates.append(max(rates[V][phase], anchor*(1-gain/100)))
    slot_cost = cost.prices(*slot_rates, max(draw, reference[2]), max(export, reference[3]))
    print_rates("Slot stress mixed ms, plain ms and T4-years", [*slot_rates, *slot_cost])
    matched = improved = True
    for i, bill in enumerate(cost.detail(*rates[V], draw, export)):
        print_rates(f"Case {i} primary, retries, fixed, screen, included arithmetic, total years",
                    [bill.primary, bill.retries, bill.fixed, bill.screen, bill.phases, bill.total])
        for label, benchmark in (("O", totals[O]), ("F", totals[P]),
                                 ("frozen", frozen), ("earlier", EARLIER)):
            ref = benchmark[i]
            print_rates(f"vs {label} years saved, %, speedup",
                        [ref-bill.total, 100*(1-bill.total/ref), ref/bill.total])
        matched &= bill.total < min(totals[O][i], totals[P][i])
        improved &= bill.total < frozen[i]
        assert stress[i] >= bill.total
        assert slot_cost[i] >= bill.total
    print("Matched prices pass", matched, "below frozen at both densities", improved)
    return matched, improved


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable receipt verification assertions")
    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    cli.add_argument("four")
    cli.add_argument("--replication")
    args = cli.parse_args()
    with localcontext() as context:
        context.prec = 60
        first = parser.replay("four", args.four)
        device = evaluate(first)
        prior = sustained.previous()
        matched, _ = compare([first], prior)
        print("Shift four qualifies for replication", device and matched)
        if args.replication:
            if not device or not matched or args.replication == args.four:
                cli.error("replication requires a first pass and a distinct receipt")
            second = parser.replay("one", args.replication)
            replicated = evaluate(second)
            combined, improved = compare([first, second], prior)
            print("Qualified to lower projection pending independent audit", replicated and combined and improved)
