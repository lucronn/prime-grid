"""Replay the four-engine GFN transpose experiment and its matched discovery costs."""

from argparse import ArgumentParser
from dataclasses import dataclass
from decimal import Decimal, localcontext

import gfn_warp_calibrated_replay as calibrated
from gfn_pair_replay import KERNELS
from gfn_warp_replay import receipt_parser
from gfn_warp_soak_replay import measurements, print_rates
from gfn_warp_vector_t4 import configuration


MANIFESTS = {
    "four": {"e4e089af7e0e0335215c90aa0f0cd5f8d04e36aa4c48bfee30fa5e5a5821d87a"},
    "one": {"26ed7142f7b965779576cc2f1573e91c607eb480e1159cdb9d81e98b0f522ecb"},
}
ORDERS = ("0132", "1203", "2310", "3021")
O, P, V, Q, F = range(5)
NAMES = ("octet", "paired", "vector")
parser = receipt_parser(configuration, MANIFESTS)
parser.KERNELS = KERNELS + calibrated.parser.KERNELS[-5:] + (
    (256, 16, "14pair_transform10vec_detail6middleE"),
)


@dataclass(frozen=True)
class Slice:
    phase: int
    cycle: int
    part: int
    order: str
    count: int
    rates: tuple

    @property
    def bracketed(self):
        return self.order[0] in "13" and self.order[-1] in "13"

    def rate(self, arm):
        if arm == F:
            return min(self.rates[P], self.rates[Q])
        return self.rates[arm]


def cross_slices(record, phase, index, count, reverse):
    direction = -1 if phase ^ reverse else 1
    offset = index//2 + 2*(index % 2) + phase + reverse
    length, remainder = divmod(count, 12)
    assert not remainder and length == 33-phase
    for part in range(12):
        row = (direction*part + offset) % 4
        rates = record(f"CROSS {part} {row} {length}", 4, length)
        yield Slice(phase, index, part, ORDERS[row], length, rates)


@dataclass(frozen=True)
class Run:
    result: parser.Result
    active: int

    def scored(self, phase):
        return [s for s in self.result.slices if s.phase == phase and s.cycle >= 4]


def read_run(point, report, bits):
    result = measurements(point, report, bits, reader=parser, damage=18,
                          cycles=10, replay_slices=cross_slices)
    # The common kernel parser has already checked the exact position and occupancy bounds.
    vector = report["trial"].splitlines()[11].split()
    assert vector[:2] == ["KERNEL", "10"]
    return Run(result, int(vector[-1]))


parser.measurements = read_run


def halves(rows):
    return [s for s in rows if s.cycle < 7], [s for s in rows if s.cycle >= 7]


def total(rows, arm):
    return sum(s.count*s.rate(arm) for s in rows)


def means(rows, arms):
    steps = sum(s.count for s in rows)
    return tuple(total(rows, arm)/steps for arm in arms)


def saving(rows, arm, reference):
    return 100*(1-total(rows, arm)/total(rows, reference))


def relative(rows, arm, reference):
    """The same phase, half and order requirements apply to both null comparisons."""
    overall = saving(rows, arm, reference)
    label = "OPVQ"[arm]+" vs "+"OPVQ"[reference]
    print(label, "saved %", round(overall, 6))
    passed = overall >= 1
    for phase in (0, 1):
        samples = [s for s in rows if s.phase == phase]
        before, after = [], []
        for s in samples:
            earlier = s.order.index(str(arm)) < s.order.index(str(reference))
            (before if earlier else after).append(s)
        assert len(before) == len(after) == 36
        groups = (samples, *halves(samples), before, after)
        savings = [saving(group, arm, reference) for group in groups]
        print_rates(f"{label} phase {phase} all, first, last, before, after %", savings)
        passed &= min(savings) > 0
    return passed


def stable(run):
    worst = 0
    for phase in (0, 1):
        first, last = halves(run.scored(phase))
        assert len(first) == len(last) == 36
        start, end = (means(group, (P, Q, V)) for group in (first, last))
        drift = [100*(b/a-1) for a, b in zip(start, end, strict=True)]
        discrepancy = [100*(p/q-1) for p, q, _ in (start, end)]
        print_rates(f"Phase {phase} P Q V drift and P/Q discrepancy by half %", drift+discrepancy)
        worst = max(worst, *map(abs, drift+discrepancy))
    return worst <= 2


def fast_control(rows, arm):
    bracket = [s for s in rows if s.bracketed]
    outside = [s for s in rows if not s.bracketed]
    assert len(bracket) == len(outside) == 72
    wins = sum(s.rate(arm) < s.rate(F) for s in rows)
    gains = [saving(group, arm, F) for group in (rows, bracket, outside)]
    print_rates(f"{NAMES[arm]} vs F wins {wins}/144, all, bracketed, outside %", gains)
    passed = min(gains[:2]) >= 1 and gains[2] > 0
    for phase in (0, 1):
        samples = [s for s in rows if s.phase == phase]
        gains = [saving(group, arm, F) for group in (samples, *halves(samples))]
        print_rates(f"{NAMES[arm]} vs F phase {phase} all, first, last %", gains)
        passed &= min(gains) > 0
    return passed


def adverse_repeats(rows):
    """Allow any observed repetition of each workload for either engine."""
    vector = paired = wins = 0
    for phase in (0, 1):
        for part in range(12):
            group = [s for s in rows if s.phase == phase and s.part == part]
            assert len(group) == len(rows)//24
            slow = max(s.count*s.rate(V) for s in group)
            fast = min(s.count*s.rate(F) for s in group)
            vector += slow
            paired += fast
            wins += slow < fast
    return wins, 100*(1-vector/paired)


def bracket_sensitivity(rows):
    """Measure the unobserved dip below both flanking controls needed to erase a 1% win."""
    bracket = [s for s in rows if s.bracketed]
    groups = {"all": bracket}
    for phase in (0, 1):
        samples = [s for s in bracket if s.phase == phase]
        for index, group in enumerate(halves(samples)):
            assert len(group) == 18
            groups[f"phase {phase} half {index}"] = group
    for name, group in groups.items():
        control = total(group, F)
        deficit = control-total(group, V)/Decimal(".99")
        gap = sum(s.count*abs(s.rate(P)-s.rate(Q)) for s in group)
        wins = sum(s.rate(V) < s.rate(F) for s in group)
        multiple = round(deficit/gap, 6) if gap else "undefined"
        print("Bracketed", name, "wins", wins, "deficit ms, %, gaps",
              round(deficit, 6), round(100*deficit/control, 6), multiple)


def evaluate(run):
    rows = run.scored(0)+run.scored(1)
    assert len(rows) == 144 and sum(s.count for s in rows) == 4680
    print_rates("Scored O P V Q F ms", [total(rows, arm) for arm in range(5)])
    kernels = run.result.kernels
    assert len(kernels) == 11
    clean = all(ok for i, ok in enumerate(kernels) if i != 7)
    print("P Q V clean", clean, "V active blocks", run.active, "O middle clean", kernels[7])
    stability = stable(run)
    nulls = [relative(rows, a, b) for a, b in ((P, Q), (Q, P))]
    paired = [relative(rows, V, control) for control in (P, Q)]
    faster = fast_control(rows, V)
    fast_control(rows, O)
    print("V vs O saved %", round(saving(rows, V, O), 6))
    passed = clean and run.active >= 3 and stability and not any(nulls) and all(paired) and faster
    print("Stable", stability, "false wins P Q", *nulls, "vector device pass", passed)
    for window, group in zip(("all", "first", "last"), (rows, *halves(rows)), strict=True):
        wins, saved = adverse_repeats(group)
        print("Worst V vs best paired", window, "wins", wins, "of 24, saved %", round(saved, 6))
    bracket_sensitivity(rows)
    return passed


def prices(runs, prior):
    """Use F at the slice level before taking means, peaks and transfer ratios."""
    floor, draw, export = prior
    rates = [[], [], []]
    for phase in (0, 1):
        samples = []
        for run in runs:
            for half in halves(run.scored(phase)):
                rounds = [means([s for s in half if s.cycle == i], (O, F, V))
                          for i in sorted({s.cycle for s in half})]
                assert len(rounds) == 3
                peaks = tuple(map(max, zip(*rounds, strict=True)))
                samples.extend((means(half, (O, F, V)), peaks))
        control = max(floor[phase], max(group[P] for group in samples))
        rates[P].append(control)
        for arm in (O, V):
            transferred = max(control*group[arm]/group[P] for group in samples)
            rates[arm].append(max(transferred, max(group[arm] for group in samples)))

    draw = max(draw, *(max(map(max, run.result.draw.values())) for run in runs))
    export = max(export, *(max(map(max, run.result.export.values())) for run in runs))
    return rates, draw, export


def compare(runs, prior):
    passed = calibrated.campaign_costs(prior, prices(runs, prior), NAMES)
    print("Vector cost pass at both densities", V in passed)
    return V in passed


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    cli.add_argument("four")
    cli.add_argument("--replication")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("enable replay assertions")
    with localcontext() as context:
        context.prec = 60
        prior = calibrated.previous()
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
            print("Replicated device and cost gates", passed)
