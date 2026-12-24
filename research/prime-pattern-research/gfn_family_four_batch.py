"""Price longer-lived screening workers using existing published candidate schedules."""

from argparse import ArgumentParser
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from pathlib import Path

from flint import ctx

from gfn_family_column_price import BATCH_SECONDS, EARLY, PLANS, WINDOWS
from gfn_family_four_marginal import YEAR, decimal, roots, split
from gfn_family_ordinal_price import CONTROLS


SETUP = 1000 * F(BATCH_SECONDS)
GROUPS = (1, 2, 4, 8, 16)


def calls(windows, groups):
    size = 64*groups
    return (windows+size-1)//size


def release(windows, groups, setup):
    count = calls(windows, 1)
    fewer = count-calls(windows, groups)
    # Partition started 64-window groups, including the incomplete tail.
    full, last = divmod(count, groups)
    assert fewer == full*(groups-1)+max(0, last-1)
    return fewer*setup


def incumbent():
    jobs = PLANS[D(1)]
    assert (jobs.jobs, jobs.grants) == (1_582_313, 3_152_037)
    base = F(CONTROLS[D(1)])
    windows = WINDOWS-EARLY
    assert calls(windows, 1) == 6_915_954_731
    print("Fixed schedule, late windows and displayed delivery", windows, jobs.score)
    for g in GROUPS:
        saved = release(windows, g, SETUP)
        print("Group, calls, saved years, displayed bill, saved %, slack ms per window",
              g, calls(windows, g), *[round(decimal(x), 9) for x in (
                  saved/YEAR, base-saved/YEAR, 100*saved/(base*YEAR), saved/windows)])
    print("Free setup ceiling in years", round(decimal(calls(windows, 1)*SETUP/YEAR), 9))


@dataclass(frozen=True)
class Price:
    tick: int
    windows: int
    jobs: int
    grants: int
    amount: F


def threshold(lines, base, versus):
    """Extra ms per window at which every candidate loses to the comparison."""
    limits = []
    for row in lines:
        if versus == "depth":
            if row.tick <= base.tick:
                continue
            added = row.windows-base.windows
        else:
            added = row.windows
        limits.append(((base.amount-row.amount)/added, row.tick))
    value, tick = max(limits)
    assert value > 0
    for sign in (-1, 1):
        fee = value + sign*F(1, 10**12)
        best = min(row.amount + fee*row.windows for row in lines
                   if versus != "depth" or row.tick > base.tick)
        reference = base.amount + (fee*base.windows if versus == "depth" else 0)
        assert sign*(best-reference) > 0
    print("Extra ms per late window for tie vs", versus, round(decimal(value), 10), tick/16)


def alternative(density, plans, scores, funded):
    assert [p.tick for p in plans] == list(range(1312, 1361))
    bills = [split(p, F(1), funded) for p in plans]
    for p in plans:
        lower, upper = scores[p.tick]
        assert lower < roots.height.TARGET <= upper

    def regroup(bill, groups, share=F(1)):
        p = bill.plan
        windows = p.windows-EARLY
        credit = share*release(windows, groups, roots.depth.SETUP_MS)
        cost = bill.cost()-credit
        # Rebuild the late charge from the original timed window and two setup counts.
        new = (windows-1)//(64*groups)+1
        old = (windows-1)//64+1
        starts = new + decimal(1-share)*(old-new)
        direct = D("1.1880153")*(windows*D("109.9594984375")+starts*D("353.919623"))
        assert abs(decimal(cost-bill.remainder)-direct) < D("1e-24")
        return Price(p.tick, windows, p.jobs, p.grants, cost)

    def best(g, share=F(1)):
        return min((regroup(bill, g, share) for bill in bills), key=lambda r: r.amount)

    old = best(1)
    expected = D("92111.947095") if density == 1 else D("93026.201518")
    assert old.tick == 1350 and round(decimal(old.amount/YEAR), 6) == expected
    print("Relative yield", density, "first group count with deeper optimum",
          next((g for g in range(2, 17) if best(g).tick > old.tick), None))
    scenarios = [(g, F(1)) for g in GROUPS] + [(8, F(1, 2))]
    for g, share in scenarios:
        choice = best(g, share)
        fixed = share*release(old.windows, g, roots.depth.SETUP_MS)
        saved = old.amount-choice.amount
        assert saved >= fixed
        print("Groups, reuse, depth, jobs, grants, years, fixed saving, total, %, speedup",
              g, share, choice.tick/16, choice.jobs, choice.grants,
              *(round(decimal(x), 9) for x in (choice.amount/YEAR, fixed/YEAR, saved/YEAR,
                                               100*saved/old.amount, old.amount/choice.amount)))
    lines = [regroup(bill, 8) for bill in bills]
    threshold(lines, next(p for p in lines if p.tick == old.tick), "depth")
    threshold(lines, old, "original")
    free = min(bill.remainder + roots.timed(bill.plan) for bill in bills)
    print("Free setup, maximum saving across menu", round(decimal((old.amount-free)/YEAR), 9))
    lower, upper = scores[best(8).tick]
    print("Eight-group delivery bracket", round(lower, 16), round(upper, 16))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable pricing cross-checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("inputs", type=Path, nargs=3, help="40-bit inventory and two archived rank files")
    with ctx.workprec(224), localcontext() as context:
        context.prec = 70
        paths = cli.parse_args().inputs
        incumbent()
        for data in roots.plans_for(paths):
            alternative(*data)
