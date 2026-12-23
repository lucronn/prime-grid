"""Price matched clipped and packed timings at the two doubled-grid quotas."""

from contextlib import redirect_stdout
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from functools import cache

import gfn_clipped_pool as pool
import gfn_doubled_order as grid
from gfn_bases import FLOOR, YEAR, archived_rates
from gfn_checks import SPAN
from gfn_doubled_screen import SAMPLING_RISK
from gfn_joint_quota import Terms


SCREEN_YEARS = D("2727.51")  # Upper pass fraction and density, rounded up.
QUOTAS = (
    ("nominal", Terms(), D("112760.60735088")),
    ("stress", pool.STRESS, D("113927.50653905")),
)


@dataclass(frozen=True)
class Budget:
    name: str
    reference: D
    jobs: int
    retries: int
    fixed_years: D

    def primary_years(self, rates):
        mixed, plain = rates
        # The largest possible sum of v2(D) over the admitted jobs follows
        # from the surviving grid histogram in gfn_doubled_order.py.
        shifted_steps = grid.L*(3*self.jobs+2_557_519)
        exposure = self.jobs*(grid.MIXED*mixed+grid.PLAIN*plain)
        return (exposure+max(plain-mixed, D(0))*shifted_steps)/YEAR

    def saving(self, rates):
        return self.reference-self.fixed_years-self.primary_years(rates)


@cache
def model():
    with localcontext(prec=55), redirect_stdout(None):
        initial, retry, fixed, _, primary, difference, _ = grid.prices()
        adopted = grid.two_term_rates()
        retry_peak = max(archived_rates()["paired"])
        assert primary == grid.MIXED*adopted[0]+grid.PLAIN*adopted[1]
        assert difference == adopted[1]-adopted[0]
        budgets = []
        for name, law, reference in QUOTAS:
            jobs, previous, score = grid.rectangle.quota(
                79, law, grid.LIVE, extra_debit=grid.DEBIT+pool.LOOKUP_RISK)
            assert previous < FLOOR <= score-SAMPLING_RISK
            retries = pool.retry_limit(jobs, reserved=7*grid.SLOTS)
            other = jobs*(initial-primary)+retries*retry+fixed
            budgets.append(Budget(name, reference, jobs, retries, other/YEAR+SCREEN_YEARS))
    return adopted, retry_peak, tuple(budgets)


def rates_for(run, adopted, half=None):
    """Inputs in ms per step, projected phase rates in seconds per step."""
    rates = []
    for index, baseline in enumerate(adopted):
        clipped, packed = run[index], run[index+2]
        if half is not None:
            clipped, packed = clipped[half], packed[half]
        rate = max(baseline, baseline*sum(packed)/sum(clipped))
        if half is None:
            rate = max(rate, max(packed)/1000, baseline*max(packed)/max(clipped))
        rates.append(rate)
    return tuple(rates)


def evaluate(runs):
    """One or two trials, each with clipped mixed/plain then packed mixed/plain."""
    if len(runs) not in (1, 2) or any(len(run) != 4 for run in runs):
        raise ValueError("expected one or two four-row trials")
    for run in runs:
        for row in run:
            if len(row) != 8 or any(not isinstance(x, D) or not x.is_finite() or x <= 0 for x in row):
                raise ValueError("each row needs eight positive finite Decimal timings")

    with localcontext(prec=55):
        adopted, retry_peak, budgets = model()
        trials = [rates_for(run, adopted) for run in runs]
        rates = tuple(max(phase) for phase in zip(*trials, strict=True))
        passed = True
        for number, run in enumerate(runs, 1):
            for half in (slice(0, 4), slice(4, 8)):
                local = rates_for(run, adopted, half)
                savings = [budget.saving(local) for budget in budgets]
                print("Trial, first block, half savings in nominal and stressed T4-years",
                      number, half.start+1, *(round(x, 8) for x in savings))
                passed &= min(savings) > 0

        print("Pooled mixed and plain ms/step, fixed paired retry peak ms/step",
              *(round(rate*1000, 9) for rate in (*rates, retry_peak)))
        for budget in budgets:
            primary = budget.primary_years(rates)
            total = budget.fixed_years+primary
            saved = budget.reference-total
            passed &= saved > 0
            metrics = total, saved, 100*saved/budget.reference, budget.reference/total
            print(budget.name, "jobs, retry cap, T4-years, saved, %, speedup",
                  budget.jobs, budget.retries, *(round(x, 8) for x in metrics))
            # The gate changes only first-pass primary work. Also price a
            # retry at the slower of the paired peak and the new phase rates,
            # retaining the original five percent retry allowance.
            for scale in (D(1), D("1.02")):
                fixed_retry = budget.fixed_years+primary*scale
                excess = max(D(0), scale*max(rates)-retry_peak)
                extra = budget.retries*SPAN*D("1.05")*excess/YEAR
                print(budget.name, "primary multiplier, T4-years with fixed and raised retry rates",
                      scale, round(fixed_retry, 8), round(fixed_retry+extra, 8))
        return passed


def controls():
    adopted, _, budgets = model()
    assert [(b.jobs, b.retries) for b in budgets] == [(1_660_976, 3_304_545), (1_678_004, 3_338_383)]
    assert [round(b.fixed_years+b.primary_years(adopted), 8) for b in budgets] == [
        D("110691.45483499"), D("111795.64783745")]
    for b in budgets:
        assert b.primary_years((D(2), D(1))) == D(b.jobs*(2*grid.MIXED+grid.PLAIN))/YEAR

    def row(value):
        return [D(value)]*8

    flat = [row(5)]*4
    faster = [row(5)]*2+[row(4)]*2
    slower = [row(5)]*2+[row("5.1")]*2
    half = [[D(4)]*4+[D(5)]*4]*2+[[D("4.12")]*4+[D("4.7")]*4]*2
    peak = [row(5)]*2+[[D("4.9")]*7+[D("5.4")]]*2
    absolute = [row("6.5")]*2+[row("6.4")]*2
    mixed = [row(5), row(5), row("5.13"), row(5)]
    plain = [row(5), row(5), row(5), row("5.2")]
    assert rates_for(faster, adopted) == rates_for(half, adopted) == adopted
    assert rates_for(peak, adopted, slice(4, 8))[0] < rates_for(peak, adopted)[0]
    assert rates_for(absolute, adopted) == (D(".0064"), D(".0064"))
    nominal, stress = budgets
    assert nominal.saving(rates_for(slower, adopted)) < 0 < stress.saving(rates_for(slower, adopted))
    with redirect_stdout(None):
        assert evaluate([flat, faster])
        for trial in (slower, half, peak, absolute):
            assert not evaluate([trial])
        assert evaluate([mixed]) and evaluate([plain]) and not evaluate([mixed, plain])
    print("Synthetic quota, rate floor, valuation, half, peak and cross-trial controls passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with localcontext(prec=55):
        controls()
        evaluate([[[D(5)]*8]*4])
