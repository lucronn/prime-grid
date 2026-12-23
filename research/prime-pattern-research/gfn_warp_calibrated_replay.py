"""Verify paired-only timing anchors and the two direct GFN square costs."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from dataclasses import dataclass
from decimal import Decimal as D, localcontext

import gfn_warp_variants_replay as variants
from gfn_warp_calibrated_t4 import configuration
from gfn_warp_replay import receipt_parser
from gfn_warp_soak_replay import measurements, print_rates


MANIFESTS = {
    "four": {"94ee0b610dd2049b43f001687dbc8e59753727424383a2aea27ea9091a404d75"},
    "one": {"0274a74959245d8ee39aff2d0a1a880351abe65a1cf88a151d70e4fdbb52d449"},
}
PRIOR = {"four": "3842d64da95c40868804786802073be0", "one": "dd14705dcf864d969092502ddcd4f497"}
NAMES = ("octet", "paired", "quartet")
KERNEL_IDS = (range(10, 15), range(5), range(5, 10))
parser = receipt_parser(configuration, MANIFESTS)
parser.KERNELS += (
    (256, 15, "10quad_carry5carryILb1ELi1E"),
    (256, 15, "10quad_carry5carryILb1ELi3E"),
    (512, 32, "14pair_transform10oct_detail7columnsILb0E"),
    (512, 32, "14pair_transform10oct_detail7columnsILb1E"),
    (256, 16, "14pair_transform10oct_detail6middleE"),
    (256, 15, "9oct_carry5carryILb1ELi1E"),
    (256, 15, "9oct_carry5carryILb1ELi3E"),
)


@dataclass(frozen=True)
class Run:
    result: parser.Result
    controls: dict

    def anchor(self, phase, index):
        return sum(self.controls[phase, index])/6

    def bracket(self, phase, half):
        return (self.anchor(phase, half+2)*self.anchor(phase, half+3)).sqrt()

    def scored(self, phase):
        return [s for s in self.result.slices if s.interval == phase and s.block >= 4]


def read_run(point, report, bits):
    controls = {}
    result = measurements(point, report, bits, reader=parser, damage=18, controls=controls)
    return Run(result, controls)


parser.measurements = read_run


def halves(rows):
    return [s for s in rows if s.block < 8], [s for s in rows if s.block >= 8]


def neighboring_controls(run):
    """Compare with the two closest paired observations of the same steps."""
    reference = [D(0)]*3
    deficit = D(0)
    for phase in (0, 1):
        for half, samples in enumerate(halves(run.scored(phase))):
            for part in range(6):
                repeats = samples[part::6]
                assert len(repeats) == 4
                before = run.controls[phase, half+2][part]
                after = run.controls[phase, half+3][part]
                control = [before, *(s.rates[1] for s in repeats), after]
                for index, s in enumerate(repeats, start=1):
                    left, center, right = control[index-1:index+2]
                    hidden = min(left, right)
                    deficit += s.count*max(D(0), hidden-center)
                    reference[1] += s.count*hidden
                    for arm in (0, 2):
                        earlier = s.order.index(str(arm)) < s.order.index("1")
                        reference[arm] += s.count*min(center, left if earlier else right)
    return reference, deficit/reference[1]


def sensitivity(run, totals):
    reference, delta = neighboring_controls(run)
    print("Hidden paired deficit %", round(100*delta, 6))
    for arm in (0, 2):
        ratio = totals[arm]/reference[arm]
        print_rates(NAMES[arm]+" local reference ms, saved %, 1% deficit limit %, stressed saving %",
                    (reference[arm], 100*(1-ratio), 100*(1-ratio/D(".99")),
                     100*(1-ratio/(1-delta))))


def evaluate(run):
    scored = run.scored(0)+run.scored(1)
    assert len(scored) == 96 and sum(s.count for s in scored) == 6240
    totals = parser.totals(scored)
    print_rates("Scored ms, octet paired quartet", totals)
    faster = D(0)
    drift = [D(0)]*3
    passed = set()
    for arm in (0, 2):
        clean = all(run.result.kernels[k] for group in (arm, 1) for k in KERNEL_IDS[group])
        saved = variants.gain(scored, arm)
        print(NAMES[arm], "clean", clean, "wins", sum(s.rates[arm] < s.rates[1] for s in scored),
              "of", len(scored), "saved %", round(saved, 6))
        if clean and saved >= 1:
            passed.add(arm)

    for phase in (0, 1):
        rows = run.scored(phase)
        first, last = halves(rows)
        start, end = parser.mean_rates(first), parser.mean_rates(last)
        ratios = [100*(b/a-1) for a, b in zip(start, end, strict=True)]
        print_rates(f"Phase {phase} half drift %", ratios)
        drift = [max(d, abs(r)) for d, r in zip(drift, ratios, strict=True)]
        print_rates(f"Phase {phase} paired-only ms", [run.anchor(phase, i) for i in range(5)])
        for half, sample in enumerate((first, last)):
            means = parser.mean_rates(sample)
            bracket = run.bracket(phase, half)
            change = 100*(means[1]/bracket-1)
            print_rates(f"Phase {phase} half {half} means, bracket ms, paired discrepancy %",
                        (*means, bracket, change))
            drift[1] = max(drift[1], abs(change))
            reference = min(means[1], bracket)
            faster += sum(s.count for s in sample)*reference
            for arm in (0, 2):
                if means[arm] >= reference:
                    passed.discard(arm)

        for arm in (0, 2):
            earlier, later = [], []
            for s in rows:
                group = earlier if s.order.index(str(arm)) < s.order.index("1") else later
                group.append(s)
            assert len(earlier) == len(later) == 24
            gains = [variants.gain(group, arm) for group in (rows, first, last, earlier, later)]
            print_rates(NAMES[arm]+" saved % all, first, last, earlier, later", gains)
            if min(gains) <= 0:
                passed.discard(arm)

    for arm in (0, 2):
        saving = 100*(1-totals[arm]/faster)
        worst = max(drift[arm], drift[1])
        print_rates(NAMES[arm]+" vs faster control %, worst drift/discrepancy %", (saving, worst))
        if saving < 1 or worst > 2:
            passed.discard(arm)
    print("Device gates passed", [NAMES[i] for i in sorted(passed)])
    sensitivity(run, totals)
    return passed


def previous():
    with redirect_stdout(None):
        old = [variants.parser.replay(point, receipt) for point, receipt in PRIOR.items()]
        rates, draw, export = variants.prices(old, variants.previous())
    return rates[1], draw, export


def prices(runs, prior):
    """Half-means and half-peaks use matched controls. Also stress the denominator."""
    rates, draw, export = variants.prices([run.result for run in runs], prior)
    for phase in (0, 1):
        for run in runs:
            for half, rows in enumerate(halves(run.scored(phase))):
                means = parser.mean_rates(rows)
                anchor = run.bracket(phase, half)
                for arm in (0, 2):
                    transfer = rates[1][phase]*means[arm]/anchor
                    rates[arm][phase] = max(rates[arm][phase], transfer)
    return rates, draw, export


def compare(runs):
    prior = previous()
    return campaign_costs(prior, prices(runs, prior), NAMES)


def campaign_costs(prior, measured, names, *, require_best=False):
    """Price two challengers and their matched reference at the joint quotas."""
    import gfn_joint_exposure as exposure
    from flint import ctx

    rates, draw, export = measured
    print("Maximum draw and export ms", draw, export)
    for name, rate in zip(names, rates, strict=True):
        print(name, "mixed and plain ms", *(round(t, 12) for t in rate))
    with ctx.workprec(192), redirect_stdout(None):
        schedules = exposure.study()
    passed = {0, 2}
    assert len(schedules) == 2
    for case, extra in schedules:
        print("Density, jobs, retries, score", case.density, case.jobs,
              case.retries, round(case.score, 15))
        old = case.price(exposure.cyclic.MIXED, exposure.cyclic.PLAIN).total+extra
        slow = case.price(*prior[0], prior[1], prior[2]).total+extra
        bills = [case.price(*rate, draw, export) for rate in rates]
        costs = [bill.total+extra for bill in bills]
        print_rates("Earlier, slower, "+", ".join(names)+" T4-years", [old, slow, *costs])
        if require_best:
            print(names[2], "saved vs", names[0], "T4-years", round(costs[0]-costs[2], 6))
            if costs[2] >= costs[0]:
                passed.discard(2)
        for arm in (0, 2):
            bill = bills[arm]
            print_rates(names[arm]+" initial, retry, fixed, screening",
                        (bill.primary, bill.retries, bill.fixed, bill.screen+extra))
            saved = costs[1]-costs[arm]
            print_rates(names[arm]+" saved years, %, speedup, saved vs earlier, slower",
                        (saved, 100*saved/costs[1], costs[1]/costs[arm], old-costs[arm], slow-costs[arm]))
            if saved <= 0:
                passed.discard(arm)
    return passed


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("four")
    cli.add_argument("--replication")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("enable replay assertions")
    with localcontext() as context:
        context.prec = 60
        first = parser.replay("four", args.four)
        passed = evaluate(first)
        runs = [first]
        if args.replication:
            if not passed:
                raise ValueError("no challenger cleared shift four")
            second = parser.replay("one", args.replication)
            passed &= evaluate(second)
            runs.append(second)
        passed &= compare(runs)
        if len(runs) == 2:
            print("Replicated timing and cost gates", [NAMES[i] for i in sorted(passed)])
