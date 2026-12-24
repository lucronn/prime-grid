"""Price hypothetical screening-window ratios against the warmed 159-start control."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from dataclasses import replace
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from functools import cache
from pathlib import Path

from flint import ctx

import gfn_family_four_trio_price as trio
import gfn_family_join_pilot as pilot
import gfn_family_join_warm_price as warm


STATIC = pilot.STATIC
BASELINES = {
    (D(1), "stratified"): (1349, 1_549_682, 3_087_190, D("92165.830")),
    (D(1), "uniform"): (1348, 1_550_835, 3_089_481, D("92222.304")),
    (D(".99"), "stratified"): (1350, 1_564_182, 3_116_006, D("93080.428")),
    (D(".99"), "uniform"): (1349, 1_565_345, 3_118_317, D("93137.511")),
}


def report(density, policy, screen, rows, funded, fees, ratios):
    """Scale just the timed portion. Retain each depth's setup and all other charges."""
    def best(ratio):
        return min(row.quote(STATIC, STATIC)+(ratio-1)*timed for row, timed in rows)

    def checked(ratio):
        scaled = replace(screen, rates=tuple(rate*ratio for rate in screen.rates))
        quotes = []
        for row, timed in rows:
            adjusted = replace(row, base=row.base+(ratio-1)*timed)
            amount = adjusted.quote(STATIC, STATIC)
            trio.verify(amount, adjusted, scaled, STATIC, fees, funded)
            quotes.append((amount, row.plan, timed))
        # At an exact tie report the plan with fewer primary jobs.
        return min(quotes, key=lambda item: (item[0], item[1].jobs))

    base, old, old_timed = checked(F(1))
    assert (old.tick, old.jobs, old.grants, round(pilot.annual(base), 3)) == BASELINES[density, policy]
    print("Yield, 159-start policy, baseline timed and setup T4-years", density, policy,
          *(pilot.annual(cost) for cost in screen.charges(old.windows)))
    print("Scenario, window ratio, bits, jobs, retry grants, jobs saved, T4-years, years saved, %, speedup")
    for name, ratio in ratios.items():
        amount, plan, _ = checked(ratio)
        print(name, round(pilot.decimal(ratio), 10), plan.tick/16, plan.jobs, plan.grants,
              old.jobs-plan.jobs, pilot.annual(amount), pilot.annual(base-amount),
              round(pilot.decimal(100*(1-amount/base)), 8), round(pilot.decimal(base/amount), 9))

    # Each deeper plan catches the baseline when its extra timed saving pays its premium.
    drop = min((row.quote(STATIC, STATIC)-base)/(timed-old_timed)
               for row, timed in rows if row.plan.jobs < old.jobs)
    epsilon = F(1, 10**12)
    assert epsilon < drop < 1-epsilon
    amount, tied, _ = checked(1-drop)
    assert tied.jobs < old.jobs and amount == base-drop*old_timed
    assert best(1-drop+epsilon) == base-(drop-epsilon)*old_timed
    assert best(1-drop-epsilon) < base-(drop+epsilon)*old_timed
    print("First fewer-job tie, window reduction %, depth, jobs saved",
          round(pilot.decimal(100*drop), 9), tied.tick/16, old.jobs-tied.jobs)
    for saving in (F(".001"), F(".01")):
        target = base*(1-saving)
        required = min((row.quote(STATIC, STATIC)-target)/timed for row, timed in rows)
        assert epsilon < required < 1-epsilon
        amount, plan, _ = checked(1-required)
        assert best(1-required-epsilon) < amount == target < best(1-required+epsilon)
        print("Total saving %, required window reduction %, depth, jobs saved",
              pilot.decimal(100*saving), round(pilot.decimal(100*required), 9),
              plan.tick/16, old.jobs-plan.jobs)


def run(paths, ratio, gate_ratio, share):
    ratios = {
        "control": F(1),
        "host-window": ratio,
        "host-share": 1-share*(1-gate_ratio),
        "five-percent-share": 1-F(".05")*(1-gate_ratio),
        "free-gate": 1-share,
        "free-timed": F(0),
    }
    with redirect_stdout(None):
        factors, setup, interval = warm.clocks(warm.TRIAL.read_text())
        policies = trio.checked_screens(warm.SCREEN)
    assert max(factors.values()) <= STATIC
    costs = pilot.inventory(paths)
    caps = [cache(pilot.largest(costs, i)) for i in range(1, 4)]
    print("Assumed full-window ratio, gate ratio and original gate share",
          *(pilot.decimal(value) for value in (ratio, gate_ratio, share)))
    for density, plans, scores, funded in pilot.roots.plans_for(paths):
        assert [p.tick for p in plans] == list(range(82*16, 85*16+1))
        for policy, (screen, _) in policies.items():
            rows = []
            for plan in plans:
                before, after = scores[plan.tick]
                assert before < pilot.height.TARGET <= after
                assert plan.grants == pilot.height.check.retry_count(plan.jobs)
                timed, batches = screen.charges(plan.windows)
                price = plan.bill(STATIC, 0)+timed+batches
                rows.append((pilot.reserve(plan, price, caps, setup, interval), timed))
            report(density, policy, screen, rows, funded, (setup, interval), ratios)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all timing, delivery and independent price checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("paths", type=Path, nargs=3, help="40-bit live products and both rank streams")
    parser.add_argument("--ratio", type=F, required=True, help="new / original full-window host time")
    parser.add_argument("--gate-ratio", type=F, required=True, help="new / original host gate time")
    parser.add_argument("--share", type=F, required=True, help="original gate fraction of host window")
    args = parser.parse_args()
    if min(args.ratio, args.gate_ratio) <= 0 or not 0 <= args.share <= 1:
        parser.error("provide positive timing ratios and a share from zero through one")
    with ctx.workprec(224), localcontext(prec=70):
        run(args.paths, args.ratio, args.gate_ratio, args.share)
