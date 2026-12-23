"""Verify sustained GFN replay logs and compare new and historical campaign costs."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext

import gfn_inverse_price as pricing
from gfn_warp_replay import calibrated_rates, parser_for_warp, receipt_parser
from gfn_warp_soak_t4 import configuration


MANIFESTS = {
    "four": {"d13021da05558cb96bcdb24892023532244a2d0c8511058eabe2cc06f5deb30a"},
    "one": {"6cc407b53b8ef4844c38cee09940ea60bb533a24378856f1dd1b49faa55607d3"},
}
SCALAR = {
    "four": "8b8cc7336a9d4823a8e99e4240d2bbb8",
    "one": "edea44c120954486aac5b38336d31b55",
}
parser = receipt_parser(configuration, MANIFESTS)


def measurements(point, report, bits, *, reader=parser, damage=16, controls=None,
                 cycles=12, replay_slices=None, reference_blocks=2, sensor=None,
                 full_intervals=False):
    """Check the complete reference schedule, restores, matches and rotated orders."""
    d, _, reverse, _ = parser.POINTS[point]
    trial = reader.configuration(point)
    for key, value in trial.identity.items():
        if type(report.get(key)) is not type(value) or report[key] != value:
            raise ValueError("incorrect trial identity")
    lines = iter(report["trial"].splitlines())
    if report["trial_stderr"] or next(lines) != f"DEVICE Tesla T4 7.5 D {d} W 3":
        raise ValueError("unexpected device or trial diagnostics")
    kernels = reader.kernel_status(lines, report["build_stderr"])
    draws, exports, slices = {}, {}, []
    spent = D(0)

    def expect(label):
        if next(lines, None) != label:
            raise ValueError(f"expected {label}")

    def record(label, fields, count=1):
        nonlocal spent
        values = parser.times(next(lines), label, fields)
        spent += count*sum(values)
        return values

    def export(phase, block):
        exports[phase, block] = record(f"EXPORT {phase} {block}", 3)

    def prepare(phase):
        draw, *refresh = record(f"DRAW {phase}", 4)
        draws[phase] = tuple(draw+ms for ms in refresh)
        export(phase, -1)

    export(-1, 0)
    prepare(-1)
    for block in (27, 28, 29):
        export(-1, block)
    expect(f"START {int(bits[:29], 2):08X} GMP 0 27 28 DAMAGE {damage} 4194304")
    prepare(0)
    prepare(1)

    def block_shape(phase, block):
        count = 384 if phase else 396
        if full_intervals and phase and block == 3:
            count += 1
        start = 29+396*block
        triples = 0 if phase else bits[start:start+396].count("1")
        return count, triples

    def read_block(phase, index, repeat):
        block = reference_blocks-1 if repeat else index
        count, triples = block_shape(phase, block)
        label = f"{index} {phase}" if repeat else f"{phase} {block}"
        if repeat:
            if full_intervals:
                count = 1537 if phase else 1584
                triples = 0 if phase else bits[29:29+1584].count("1")
            if sensor is not None:
                sensor(next(lines), index, phase)
            expect(f"REPLAY {label} {count} {triples}")
            if replay_slices is not None:
                slices.extend(replay_slices(record, phase, index, count, reverse))
                expect(f"MATCH {label}")
                return
        else:
            record(f"BLOCK {label} {count} {triples}", 1, count)

        order = list(range(6))
        if (index & 1) ^ phase ^ reverse:
            order.reverse()
        for part, position in enumerate(order):
            length = count//6 if part < 5 else count-5*(count//6)
            if repeat:
                position = (position+2*index) % 6
            rates = record(f"SLICE {part} {position} {length}", 3, length)
            if repeat:
                slices.append(parser.Slice(phase, index, parser.ORDERS[position], length, rates))
        if repeat:
            expect(f"MATCH {label}")
        else:
            export(phase, block)

    for block in range(reference_blocks):
        for j in (0, 1):
            read_block(j ^ (block & 1) ^ reverse, block, False)

    def calibration(index):
        for j in (0, 1):
            phase = j ^ reverse
            count, triples = block_shape(phase, reference_blocks-1)
            length = count//6
            rates = record(f"CONTROL {index} {phase} {length} {triples}", 6, length)
            controls[phase, index] = rates

    if controls is not None:
        calibration(0)
        calibration(1)
    for cycle in range(cycles):
        if controls is not None and cycle in (4, 8):
            calibration(1+cycle//4)
        for j in (0, 1):
            phase = j ^ reverse
            if full_intervals:
                phase ^= cycle & 1
            read_block(phase, cycle, True)
    if controls is not None:
        calibration(4)
    expect(trial.success)
    if next(lines, None) is not None or spent > 1000*parser.positive(str(report["trial_seconds"])):
        raise ValueError("inconsistent timing totals or trailing output")
    return reader.Result(slices, draws, exports, all(kernels), kernels)


parser.measurements = measurements


def savings(rows, arm):
    times = parser.totals(rows)
    return 100*(1-times[2]/times[arm])


def print_rates(label, values):
    print(label, *(round(value, 6) for value in values))


def archived_trials():
    scalar = parser_for_warp(True)
    with redirect_stdout(None):
        results = [scalar.replay(point, attempt) for point, attempt in SCALAR.items()]
    for point, result in zip(SCALAR, results, strict=True):
        late = [s for s in result.slices if s.interval == 2 and s.block >= 6]
        print_rates(f"Prior {point} late ms", parser.mean_rates(late))
        for arm in (0, 1):
            after = [s for s in late if s.order.index("2") > s.order.index(str(arm))]
            print_rates(f"Prior {point} vs {arm} late and following %",
                        (savings(late, arm), savings(after, arm)))
    return results


def evaluate(result):
    warm = [s for s in result.slices if s.block < 4]
    rows = [s for s in result.slices if s.block >= 4]
    assert sum(s.count for s in rows) == 6240
    print_rates("Warmup, scored arithmetic seconds",
                [sum(parser.totals(group))/1000 for group in (warm, rows)])
    relative = result.clean
    drift = []
    for phase in (0, 1):
        samples = [s for s in rows if s.interval == phase]
        first = [s for s in samples if s.block < 8]
        last = [s for s in samples if s.block >= 8]
        for name, half in (("first", first), ("last", last)):
            print_rates(f"Phase {phase} {name} half ms", parser.mean_rates(half))
        change = [100*(b/a-1) for a, b in zip(parser.mean_rates(first), parser.mean_rates(last), strict=True)]
        print_rates(f"Phase {phase} drift %", change)
        drift.extend(map(abs, change))
        for arm in (0, 1):
            before, after = [], []
            for s in samples:
                group = before if s.order.index("2") < s.order.index(str(arm)) else after
                group.append(s)
            assert len(before) == len(after) == 24
            gains = [savings(g, arm) for g in (samples, first, last, before, after)]
            print_rates(f"Phase {phase} vs {arm} saved % all, first, last, before, after", gains)
            relative &= min(gains) > 0

    gains = [savings(rows, arm) for arm in (0, 1)]
    print_rates("Scored time saved % vs original, rounded", gains)
    # Each six-round cycle balances the first and last engine exactly.
    for start in (4, 5, 6):
        cycle = [s for s in rows if start <= s.block < start+6]
        print_rates(f"Balanced rounds {start} through {start+5} saved %",
                    [savings(cycle, arm) for arm in (0, 1)])
    relative &= min(gains) >= 1
    stable = max(drift) <= 2
    print("Resource and relative gates", relative, "stable", stable, "max drift %", round(max(drift), 6))
    return relative, stable


def compare(prior, repeats):
    old, old_draw, old_export = calibrated_rates(prior)
    rates, draw, export = calibrated_rates(prior, repeats)
    print("Maximum preparation and export ms", draw, export)
    for name, rate in zip(("original", "rounded", "warp"), rates, strict=True):
        print_rates(name+" mixed and plain ms", rate)
    matched = historical = True
    for case in pricing.campaigns():
        costs = [case.price(*rate, draw, export).total for rate in rates]
        published = case.price(*pricing.ORIGINAL).total
        previous = case.price(*old[2], old_draw, old_export).total
        print("Density, success", case.density, round(case.score, 12))
        print_rates("Original, rounded, warp T4-years", costs)
        print_rates("Savings vs repriced controls %", [100*(1-costs[2]/c) for c in costs[:2]])
        print_rates("Years saved vs published, previous warp", [published-costs[2], previous-costs[2]])
        matched &= costs[2] < min(costs[:2])
        historical &= costs[2] < published
    print("Matched cost gates", matched, "historical cost gates", historical)
    return matched


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    cli.add_argument("four", nargs="?", help="shift-four repeat receipt")
    cli.add_argument("--replication", help="shift-one repeat receipt")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    if args.replication and not args.four:
        cli.error("replication requires a shift-four receipt")
    with localcontext() as context:
        context.prec = 60
        prior = archived_trials()
        repeats = []
        passed = True
        for point, attempt in (("four", args.four), ("one", args.replication)):
            if attempt:
                result = parser.replay(point, attempt)
                relative, stable = evaluate(result)
                passed &= relative and stable
                repeats.append(result)
        matched = compare(prior, repeats)
        if repeats:
            print("Replicated sustained gain", len(repeats) == 2 and matched and passed)
