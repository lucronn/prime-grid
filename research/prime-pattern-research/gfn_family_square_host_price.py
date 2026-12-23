"""Price host ratios only as hypothetical device transfers at the same raw setup."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from math import ceil

from flint import ctx

from gfn_family_square_frontier import (
    Point, RAW, REFERENCE, SETUP, YEAR, check_anchors, depth_grid, square,
)

# Round the four-panel and two-run per-width CPU maxima up at seven
# decimal places. These are observations from gfn_family_square_host.md.
RATIOS = {"B": ("2.1043862", "2.3685478"), "C": ("1.6171698", "1.8209362")}
STOCK = 1_680_656
VARIANCE = 3_684_621*F("0.251428611")


def shortage(jobs):
    assert jobs < STOCK
    return ceil(VARIANCE/(4*(STOCK-jobs)))


def replace_plan(point, groups, fees, debit, density=D(1)):
    with redirect_stdout(None):
        plan = square.crossing(density, point.plan.windows, D(debit))
    assert shortage(plan.jobs) <= debit
    fixed, _ = square.charges(plan, fees)
    base, steps = square.most_expensive(groups, plan.jobs, square.RATE)
    return Point(point.bits, plan, (fixed+base+steps*square.RATE)/YEAR)


def stressed(row, raw, groups, fees, mixed):
    base, steps = square.most_expensive(groups, row.plan.jobs, mixed)
    fixed, _ = square.charges(row.plan, fees)
    late = row.cost(raw, SETUP)-row.base
    return (fixed+base+steps*mixed)/YEAR + late


def price(groups, fees, arm, points):
    if arm=="C":
        # Check the five-job reserve before scoring. At the shallow edge
        # substitute the actual larger shortage bound and recheck quotas.
        for i, row in enumerate(points):
            debit = shortage(row.plan.jobs)
            if debit>5:
                print("Raised reserve", round(row.bits, 4), row.plan.jobs, debit)
                points[i] = replace_plan(row, groups, fees, debit)
        assert all(row.plan.jobs<=1_634_335 or shortage(row.plan.jobs)==6 for row in points)
    for kind, ratio in zip(("panel", "width"), RATIOS[arm], strict=True):
        raw = F(ratio)*RAW
        winner = min(points, key=lambda r: r.cost(raw, SETUP))
        plan = winner.plan
        bill = winner.cost(raw, SETUP)
        assert bill == stressed(winner, raw, groups, fees, square.RATE)
        saving = REFERENCE-bill
        print(arm, kind, "ms, bits, windows, jobs, grants, score", float(raw), round(winner.bits, 4),
              plan.windows, plan.jobs, plan.grants, round(plan.score, 16))
        print("Years, saved years, %, speedup, absolute late years",
              *(round(float(x), 8) for x in
                (bill, saving, 100*saving/REFERENCE, REFERENCE/bill, bill-winner.base)))
        if arm=="C" and kind=="panel":
            fixed, _ = square.charges(plan, fees)
            tie = square.threshold(groups, plan.jobs, (REFERENCE-(bill-winner.base))*YEAR-fixed)
            assert stressed(winner, raw, groups, fees, tie)==REFERENCE
            print("Mixed ms and slowdown % to tie", float(tie), float(100*(tie/square.RATE-1)))
            slower = stressed(winner, raw, groups, fees, square.RATE*F("1.0025"))
            loss = replace_plan(winner, groups, fees, 5, density=D(".99"))
            print("At same depth, 0.25% mixed slowdown, C-only 1% yield loss, jobs after yield loss",
                  float(slower), float(loss.cost(raw, SETUP)), loss.plan.jobs)
            print("Tie raw ms, fixed setup", float(max(r.raw_limit(REFERENCE) for r in points)))


def main():
    rows, columns = square.geometry()
    low, high, terminal = square.proof(rows, columns)
    classes, bottom, top = square.census(rows, columns, low, high)
    suffix = square.N-1
    fees = square.overheads({2: (bottom-suffix, top-suffix, suffix)}, terminal)
    groups = square.coefficients(classes)
    full = depth_grid(groups, fees)
    check_anchors(full)
    price(groups, fees, "B", full)
    price(groups, fees, "C", depth_grid(groups, fees, shortage=D(5)))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable all accounting checks")
    with localcontext() as context, ctx.workprec(224):
        context.prec = 60
        main()
