"""Certify the nominal grid choice after lowering the mixed cost, using three prefix sums."""

from argparse import ArgumentParser
from decimal import Decimal as D, ROUND_FLOOR, localcontext

from flint import ctx

import gfn_discovery_fingerprint_optimum as grid
import gfn_family_column_price as price


def lower_charge(plan, setup, peaks):
    """The sum of the largest k sorted keys is concave. Interpolate below it."""
    jobs = plan.jobs
    center = price.PLANS[D(1)]
    knots = [(n, repeated, distinct) for n, _, repeated, distinct in (grid.NEW, grid.OLD)]
    knots.insert(1, (center.jobs, center.repeated, center.distinct))
    assert grid.NEW[1] == center.rank == grid.OLD[1]
    assert 1_500_000 < knots[0][0] <= jobs <= knots[-1][0] < 1_600_000
    limits = price.prefix.limits(jobs)
    assert limits[:-1] == price.prefix.limits(center.jobs)[:-1] and len(limits) == 16
    assert limits[-1][1] <= center.rank and limits[-2][1]+limits[-1][0] <= center.rank
    # The last suffix is disjoint from the first 15 blocks. The repeated
    # upper sum charges its peak at the same rank for every added job.
    left, right = knots[:2] if jobs <= center.jobs else knots[1:]
    span = right[0]-left[0]
    assert (right[1]-left[1]) % span == 0
    assert (center.repeated-grid.NEW[2])*(grid.OLD[0]-center.jobs) == (
        grid.OLD[2]-center.repeated)*(center.jobs-grid.NEW[0])
    sums = [(left[i]*(right[0]-jobs)+right[i]*(jobs-left[0]))//span for i in (1,2)]
    work = tuple(price.blocks.amount(key,jobs) for key in sums)
    case = price.blocks.depth.budget(D(1),jobs,plan.grants,price.EARLY,price.prefix.FEES)
    pilot, full = price.blocks.bill(case,work,price.prefix.STEPS,extra=True)
    samples = D(86400)*(1+int((plan.windows << 22)>grid.depth.LOW))/price.YEAR
    assert full+samples <= plan.base+D("1e-46")
    cost = price.matched(case,(pilot,full),setup,peaks)
    late = plan.windows-price.EARLY
    screen = late*price.SCREEN_SECONDS*price.MARGIN**2
    fixed = 86400+((late+63)//64)*price.BATCH_SECONDS
    return max(cost)+samples+(screen+fixed)/price.YEAR


def check(rate, setup, peaks):
    assert 0 < rate <= price.K
    assert setup >= price.blocks.SETUP_MS and all(
        x >= y for x,y in zip(peaks,price.blocks.PEAKS,strict=True))
    menu, target = grid.plans()
    assert len(menu)==14 and all(plan.score >= target for plan in menu)
    current, = [plan for plan in menu if plan.windows==price.WINDOWS]
    assert current.jobs==price.PLANS[D(1)].jobs and current.grants==price.PLANS[D(1)].grants
    _, control, proposal, _ = price.estimates(D(1),rate,setup,peaks)
    per_job = D(price.ELIGIBLE)/price.blocks.rates.YEAR_MS
    gaps, ties = [], []
    for plan in menu:
        before = lower_charge(plan,setup,peaks)
        after = before-plan.jobs*per_job*(price.K-rate)
        if plan == current:
            assert abs(after-proposal)<D("1e-45") and abs(before-control)<D("1e-45")
            continue
        assert before>control
        gaps.append((after-proposal,grid.BITS(plan.windows),plan.jobs))
        if plan.jobs > current.jobs:
            limit = (before-control)/((plan.jobs-current.jobs)*per_job)
            ties.append((limit,grid.BITS(plan.windows)))
    delta, depth, jobs = min(gaps)
    limit, challenger = min(ties)
    print("Current cutoff, price, closest competing lower bound gap, depth and jobs",
          round(grid.BITS(current.windows),6),round(proposal,9),round(delta,9),round(depth,6),jobs)
    print("Certified optimal among 14 at mixed saving below us/step, limiting depth",
          (1000*limit).quantize(D('1e-9'),rounding=ROUND_FLOOR),round(challenger,6))
    return delta > 0


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable verification checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("mixed_ms",type=D)
    cli.add_argument("--charges",type=D,nargs=4,metavar=("SETUP","PUBLISH","RESTORE","REDRAW"))
    args = cli.parse_args()
    with localcontext() as context, ctx.workprec(224):
        context.prec = 60
        setup, *peaks = args.charges or [price.blocks.SETUP_MS,*price.blocks.PEAKS]
        print("Certificate passed",check(args.mixed_ms,setup,tuple(peaks)))
