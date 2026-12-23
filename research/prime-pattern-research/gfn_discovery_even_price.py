"""Reprice the single-dot carry at the measured 82.6875-bit screening depth."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext

from flint import ctx

import gfn_discovery_even_receipt as receipt
import gfn_discovery_fingerprint_price as screen
from gfn_discovery_even_t4 import configuration
from gfn_discovery_fingerprint_depth import blocks, prefix
from gfn_discovery_joint_receipt import groups, load_report, timing
from gfn_discovery_match_t4 import manifest
from gfn_discovery_signed_middle_price import matched


MANIFESTS = {
    484: "011cd86cccd322c89e25b16bf3a87992833ae8a3fe190b033234e9487d23d8f1",
    538: "d2462ad70b6f5ac57d0b0a7599f7d02113b7acaafae66667d60b903362041348",
}
WINDOWS = 442_688_211_600
CONNECTED = "d3ed31d1c1b44309ce42f35e6deafa34d4b5cb722cea3d6399fe60e2f713f6fa"


def inputs(report, trial):
    """Retain the original timing gate. Reconstruct the charge from the pairs."""
    with redirect_stdout(None):
        passed = receipt.assess(report, trial)
    rows, boundaries, _, setup, scales = receipt.read(report, trial)
    durations = {}
    peak = D(0)
    for clock, label in enumerate(("GPU", "host")):
        control = [rows[r, 0, "K"][clock] for r in timing.ROUNDS]
        candidate = [rows[r, 0, "B"][clock] for r in timing.ROUNDS]
        for key, indices in groups(0).items():
            before = sum(control[r] for r in indices)
            after = sum(candidate[r] for r in indices)
            durations[label, key] = after/before
        peak = max(peak, max(candidate)/timing.STEPS[0])
        print(label, "mixed total K and B ms", sum(control), sum(candidate))
        if clock == 0:
            conversions = sum(sum(scales[r, 0]) for r in timing.ROUNDS)
            print("Conversions ms and diagnostic % saved excluding them",
                  conversions, round(100*(1-(sum(candidate)-conversions)/sum(control)), 7))
    worst = max(durations, key=durations.get)
    # The historical grouping calls the first arm S and the second K.
    name = {"S first": "K first", "K first": "B first"}.get(worst[1], worst[1])
    print("Original gate, worst mixed group, ratio, B peak ms", passed,
          worst[0], name, round(durations[worst], 10), round(peak, 9))
    peaks = tuple(map(max, zip(*boundaries.values(), strict=True)))
    return passed, durations[worst], peak, sum(setup.values()), peaks


def baseline():
    """Replay both fee branches because changed checkpoint costs can switch the maximum."""
    with redirect_stdout(None):
        setup, _, rate, _, _ = screen.receipts()
        screen.depth.supply()
        ranks = {rank for n, _, _ in prefix.quotas().values() for _, rank in prefix.limits(n)}
        keys = prefix.inventory()[-1]
        menu, target = screen.optimum.plans()
    assert (rate, setup) == (D(".070374079"), D(".353919623"))
    assert min(menu, key=lambda plan: screen.bill(plan, rate, setup)[0]).windows == WINDOWS
    assert len(ranks) == 22
    for density in screen.depth.PREFIXES:
        case, work, score = screen.exact_work(keys, ranks, density, WINDOWS, target)
        plan = screen.exact_plan(keys, ranks, density, WINDOWS, target)
        assert (case.jobs, case.starts, score) == (plan.jobs, plan.grants, plan.score)
        costs = screen.bill(plan, rate, setup)
        if density == 1:
            assert round(costs[0], 6) == D("95411.991247")
            assert (case.jobs, case.starts) == (1_582_313, 3_152_037)
        late = WINDOWS-screen.EARLY
        # Two sampling days in exact_plan and another in bill.
        screen_time = (late*rate*screen.MARGIN**2+((late+63)//64)*setup+3*86400)/screen.YEAR
        ordinary = blocks.bill(case, work, prefix.STEPS, extra=True)
        historical = tuple(cost+screen_time for cost in ordinary)
        assert abs(max(historical)-costs[0]) < D("1e-46")
        yield case, score, historical


def price(records):
    old_rate = blocks.K_RATES[0]
    valid, ratios, peaks, setups, boundaries = zip(*records, strict=True)
    rate = max(max(peaks), old_rate*max(ratios))
    setup = max(blocks.SETUP_MS, *setups)
    common = tuple(map(max, zip(blocks.PEAKS, *boundaries, strict=True)))
    print("Mixed K, B, combined setup, publication, restore, redraw ms",
          old_rate, round(rate, 9), setup, *common)
    cheaper = True
    for case, score, historical in baseline():
        control = matched(case, historical, setup, common)
        prior, reference = max(historical), max(control)
        assert reference >= prior
        slope = D(case.jobs*prefix.STEPS[0])/blocks.rates.YEAR_MS
        # A uniform change on each primary leaves cost ordering and retries intact.
        total = reference+slope*(rate-old_rate)
        tie = old_rate-(reference-prior)/slope
        assert abs(reference+slope*(tie-old_rate)-prior) < D("1e-46")
        print("Yield, jobs, retry grants, score", case.density, case.jobs,
              case.starts, round(score, 15))
        print("Historical, matched, proposed, saving vs historical, vs matched, %, speedup",
              *(round(x, 6) for x in (prior, reference, total, prior-total,
                                      reference-total, 100*(1-total/prior), prior/total)))
        print("Extra setup and checkpoint cost in years, tie and 1% target ms",
              round(reference-prior, 6), round(tie, 9), round(tie-prior/(100*slope), 9))
        cheaper &= total < min(prior, reference)
    print("Original gates, updated price, combined pass", all(valid), cheaper, all(valid) and cheaper)
    return all(valid) and cheaper


def main():
    if not __debug__:
        raise RuntimeError("Enable all receipt and cost checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("primary", help="Released d=484 attempt ID")
    parser.add_argument("--replication", help="Released d=538 attempt ID")
    parser.add_argument("--connected", help="Released two-path d=484 attempt ID")
    args = parser.parse_args()
    if args.connected is not None and args.replication is None:
        parser.error("--connected requires --replication")
    with localcontext() as decimal, ctx.workprec(224):
        decimal.prec = 60
        records = []
        for d, attempt in ((484, args.primary), (538, args.replication)):
            if attempt is None:
                continue
            trial = configuration(d)
            assert manifest(trial.payload()) == MANIFESTS[d]
            records.append(load_report(trial, attempt, expected_manifest=MANIFESTS[d], parser=inputs))
        if args.connected is not None:
            from gfn_discovery_even_connected import Trial, verify

            assert manifest(Trial.payload()) == CONNECTED
            records.append(verify(args.connected, CONNECTED))
        price(records)


if __name__ == "__main__":
    main()
