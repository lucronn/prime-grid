"""Validate complete-interval T4 receipts and compare costs at matched odds."""

from argparse import ArgumentParser
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
import re

import gfn_ring_campaign_replay as prior
import gfn_ring_interval_cost as cost
from gfn_ring_interval_t4 import ROUNDS, WARMUP, configuration
from gfn_warp_replay import receipt_parser
from gfn_warp_soak_replay import measurements, print_rates


MANIFESTS = {
    "one": {"17ce157abbde44b3a7ba210e4a24558b007a96910b243ae08d37ed37180bd09f"},
    "four": {"39f836e89487f56fa784e3534e212016a36deefed44c01ceb079aca98de0625b"},
}
parser = receipt_parser(configuration, MANIFESTS)
parser.kernel_status = prior.kernel_status


@dataclass(frozen=True)
class Pair:
    phase: int
    index: int
    first: int
    count: int
    original: D
    split: D


def interval(record, phase, index, count, reverse):
    # The parity of the three low bits gives 01101001 in the scored rounds.
    visit = index if index < WARMUP else index-WARMUP
    first = (visit.bit_count() & 1) ^ phase ^ (1-reverse)
    original, split = record(f"INTERVAL {first} {count}", 2, count)
    yield Pair(phase, index, first, count, original, split)


def read_run(point, report, bits):
    readings = {}

    def sensor(line, index, phase):
        match = re.fullmatch(rf"SENSOR {index} {phase} ([0-9]+) ([0-9]+)", line)
        if not match:
            raise ValueError("invalid sensor record")
        clock, temp = map(int, match.groups())
        if not (1 <= clock <= 3000 and 0 <= temp <= 120):
            raise ValueError("invalid clock or temperature")
        readings[index, phase] = clock, temp

    result = measurements(point, report, bits, reader=parser, damage=18, cycles=ROUNDS,
                          replay_slices=interval, reference_blocks=4, sensor=sensor,
                          full_intervals=True)
    assert len(readings) == len(result.slices) == 24 and len(result.kernels) == 14
    assert len(report["trial"].splitlines()) == 187
    occupancy = prior.sustained.resources(report)
    for start, end in ((0, WARMUP), (WARMUP, 8), (8, ROUNDS)):
        clocks, temps = zip(*(readings[i, phase] for i in range(start, end) for phase in (0, 1)))
        print("Rounds", start, end-1, "MHz", min(clocks), max(clocks), "C", min(temps), max(temps))
    return prior.sustained.Run(result, occupancy[7], min(occupancy[5:7]), readings)


parser.measurements = read_run


def scored(run, phase):
    rows = [r for r in run.result.slices if r.index >= WARMUP and r.phase == phase]
    assert [r.index for r in rows] == list(range(WARMUP, ROUNDS))
    assert all(r.count == (1537 if phase else 1584) for r in rows)
    assert all(a.first != b.first for a, b in zip(rows[::2], rows[1::2], strict=True))
    return rows


def totals(rows):
    return sum(r.count*r.original for r in rows), sum(r.count*r.split for r in rows)


def gain(original, split):
    return 100*(1-split/original)


def means(rows):
    steps = sum(r.count for r in rows)
    return tuple(t/steps for t in totals(rows))


def order_contrast(run):
    """Check the signed time-polynomials and report a drift diagnostic only."""
    pairs = [r for r in run.result.slices if r.index >= WARMUP]
    first_phase = pairs[0].phase
    logs = []
    for row in pairs:
        times = (row.original, row.split)
        logs.extend((times[row.first].ln(), times[1-row.first].ln()))

    def difference(lags, offset=0):
        values = logs[offset:offset+sum(lags)+1]
        for lag in lags:
            values = [a-b for a, b in zip(values, values[lag:])]
        value, = values
        return value

    def contrast(phase):
        return sum((r.split/r.original).ln() for r in scored(run, phase))

    a, b = contrast(first_phase), contrast(1-first_phase)
    assert abs(a-difference((1, 6, 8, 16))) < D("1e-19")
    assert abs(b+difference((1, 2, 8, 16), 2)) < D("1e-19")
    joint = difference((1, 2, 2, 2, 8, 16))/32
    assert abs(joint-(a+3*b)/32) < D("1e-19")
    print_rates("Geometric savings % first phase, other phase, 1:3 contrast",
                [100*(1-x.exp()) for x in (a/8, b/8, joint)])
    print("Sixth-difference sensitivity", round(abs(joint)/32, 10))


def evaluate(run):
    clean = all(run.result.kernels) and run.active >= 3 and run.column_blocks >= 2
    rows = scored(run, 0)+scored(run, 1)
    original, split = totals(rows)
    pooled = gain(original, split)
    print_rates("Scored ms O, V and percent saved", (original, split, pooled))
    order_contrast(run)
    passed = clean and pooled >= 1
    for phase in (0, 1):
        group = scored(run, phase)
        halves = (group[:4], group[4:])
        by_order = [[r for r in group if r.first == arm] for arm in (0, 1)]
        half_gains = [gain(*totals(half)) for half in halves]
        direct = [gain(*totals(order)) for order in by_order]
        positions = [gain(totals(by_order[slot])[0], totals(by_order[1-slot])[1])
                     for slot in (0, 1)]
        drift = [100*(b/a-1) for a, b in zip(*map(means, halves), strict=True)]
        blocks = [gain(*totals(group[i:i+2])) for i in range(0, 8, 2)]
        print_rates(f"Phase {phase} O, V ms per step, % saved", (*means(group), gain(*totals(group))))
        print_rates("Savings % halves, O first, V first, slot 1, slot 2", half_gains+direct+positions)
        print_rates("Drift % O V and adjacent block savings %", drift+blocks)
        passed &= min(half_gains+direct+positions) > 0 and max(map(abs, drift)) <= 2
    print("Native resources", clean, "timing and resource gates", passed)
    return passed


def price_rates(runs):
    original, split, adverse = [], [], []
    for phase in (0, 1):
        samples, stress = [], []
        for run in runs:
            rows = scored(run, phase)
            for half in (rows[:4], rows[4:]):
                samples.append(means(half))
                samples.append((max(r.original for r in half), max(r.split for r in half)))
            for i in range(0, 8, 2):
                pair = rows[i:i+2]
                stress.append(max(r.split for r in pair)/min(r.original for r in pair))
        anchor = max(cost.REFERENCE[phase], max(o for o, v in samples))
        original.append(anchor)
        split.append(max(max(v for o, v in samples), anchor*max(v/o for o, v in samples)))
        adverse.append(max(split[-1], anchor*max(stress)))
    draw = max(cost.REFERENCE[2], *(max(map(max, run.result.draw.values())) for run in runs))
    export = max(cost.REFERENCE[3], *(max(map(max, run.result.export.values())) for run in runs))
    return original, split, adverse, draw, export


def compare(runs):
    original, split, adverse, draw, export = price_rates(runs)
    frozen = cost.prices(*cost.REFERENCE)
    print_rates("Frozen totals", frozen)
    print_rates("Draw and export ms", (draw, export))
    for label, pair in (("Original", original), ("Split", split), ("Adverse", adverse)):
        print_rates(label+" mixed and plain ms, nominal and .99 T4-years",
                    (*pair, *cost.prices(*pair, draw, export)))
    matched = cost.prices(*original, draw, export)
    proposed = cost.prices(*split, draw, export)
    for a, b in zip(frozen, proposed, strict=True):
        print_rates("Projected years saved, %, speedup", (a-b, gain(a, b), a/b))
    passed = all(v < min(o, f) for v, o, f in zip(proposed, matched, frozen, strict=True))
    print("Both prices below matched original and frozen", passed)
    return passed


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable receipt checks")
    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    cli.add_argument("one")
    cli.add_argument("--replication")
    args = cli.parse_args()
    with localcontext() as decimal:
        decimal.prec = 60
        first = parser.replay("one", args.one)
        passed = evaluate(first)
        passed &= compare([first])
        print("Shift one qualifies for replication", passed)
        if args.replication:
            if not passed or args.replication == args.one:
                cli.error("replication requires a first pass and a distinct receipt")
            second = parser.replay("four", args.replication)
            replicated = evaluate(second)
            replicated &= compare([second])
            replicated &= compare([first, second])
            print("Replicated timing and price gates pending independent audit", replicated)
