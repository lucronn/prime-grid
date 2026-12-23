"""Price the rounded GFN pilots and optional search-list trials at equal odds."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext

import gfn_order_remainders as order
import gfn_pair_envelope as guard
from gfn_rounded_replay import replay
from gfn_dither_columns_replay import raw


phase = order.phase
carry = order.carry


def price(plan, shift, sides, anchor, mixed, plain, boundary):
    """Retain the old retry charge if higher and pay all extra boundary fees."""
    years = plan.bill(mixed, plain)
    retry_rate = max(D(0), anchor-max(mixed, plain))
    seconds = retry_rate*D("1.05")*plan.retries*carry.SPAN
    seconds += (318*plan.n+D("1.05")*plan.retries)*(boundary-phase.UPDATED)

    # The original width calculation uses the full job cost. If a job is
    # missing, the shortest terminal discount on the list may be lost too.
    saved, last = sides
    slope = 0
    if shift==4:
        slope = 4 if mixed>=plain else 5
    job = plan.other+carry.MIXED*mixed+carry.PLAIN*plain+318*phase.UPDATED
    adjusted = job-slope*order.L*(mixed-plain)
    assert adjusted > last and boundary>=phase.UPDATED
    factor = mixed/phase.budget.MIXED
    original = min(adjusted/plan.old_price, factor)
    reduced = min((adjusted-last)/plan.old_price, factor)
    seconds += plan.old_discount*(original-reduced)+10-saved
    return years+seconds/phase.YEAR


def measured_rates(trials, phase_index, baseline, *, stress=None):
    prices = [D(0)]
    for trial in trials:
        blocks = trial.rows[phase_index]
        # Each four-block transition has its own draws and checked export.
        # A faster first transition must not mask a slower continuation.
        expected = 8 if phase_index == 0 and len(trial.times) == 3 else 4
        if len(blocks) != expected:
            raise ValueError("incomplete transition for pricing")
        for start in range(0, len(blocks), 4):
            rows = blocks[start:start+4]
            before, after = (max(r[0][i] for r in rows) for i in (0,1))
            prices.extend((after/1000, baseline*after/before, baseline*raw(rows,1)/raw(rows,0)))
            if stress=="late":
                tail = rows[2:]
                prices.append(baseline*raw(tail,1)/raw(tail,0))
            elif stress=="block":
                prices.extend(baseline*new/old for (old,new), *_ in rows)
        if stress=="slice":
            prices.append(baseline*max(trial.ratios[phase_index]))
    return max(prices)


def paired_sensitivity(trials, plan, sides, boundary):
    """Reprice the control using the slowest observed original block in each phase."""
    mixed, plain = (
        max(baseline, max(row[0][0] for t in trials for row in t.rows[index])/1000)
        for index, baseline in enumerate((phase.M, phase.P))
    )
    new_mixed = measured_rates(trials, 0, mixed)
    new_plain = measured_rates(trials, 1, plain)
    after = price(plan, 4, sides, mixed, new_mixed, new_plain, boundary)
    print("Updated original and rounded mixed/plain ms", 1000*mixed, 1000*plain,
          1000*new_mixed, 1000*new_plain)
    for label, cost in (("historical", phase.UPDATED), ("common", boundary)):
        before = price(plan, 4, sides, mixed, mixed, plain, cost)
        print("Updated original with", label, "boundary, old and new T4-years, saved, %",
              *(round(x, 8) for x in (before, after, before-after, 100*(1-after/before))))
        if before < after:
            draws = 683*(318*plan.n+D("1.05")*plan.retries)
            print("Break-even reduction per preparation in ms",
                  round(1000*(after-before)*phase.YEAR/draws, 8))


def evaluate(trials):
    if trials and ([len(t.times) for t in trials] not in ([2,2], [2,2,3,3])
                   or not all(t.passed for t in trials)):
        raise ValueError("each pair of timing and correctness trials must pass")
    # Charge the largest start export even though START includes both engines.
    draw = max([D("23.203218")]+[t.peak_draw for t in trials])
    export = max([D("4.154600")]+[t.peak_export for t in trials])
    boundary = (683*draw+684*export)/1000
    print("Draw and export ms, seconds per interval",draw,export,boundary)
    if trials:
        old, new = (sum(t[i] for trial in trials for t in trial.times) for i in (0,1))
        print("Combined actual ms, savings %, speedup",old,new,100*(1-new/old),old/new)
    with redirect_stdout(None):
        fees = carry.prices()
    guard.envelope()
    guard.quotas()
    for shift in (4,1):
        with redirect_stdout(None):
            _, pairs = order.axis_histograms(shift)
        for rate in (D(1),D(".99")):
            with redirect_stdout(None):
                plan = phase.build(shift,rate,fees)
            sides = order.savings(pairs,shift,"gates",plan.n,fees[-1])
            print("Shift, density, jobs, retries",shift,rate,plan.n,plan.retries)
            if len(trials) == 4 and shift == 4 and rate == 1:
                paired_sensitivity(trials, plan, sides, boundary)
            for anchor in (phase.M,phase.ADVERSE):
                before = price(plan,shift,sides,anchor,anchor,phase.P,phase.UPDATED)
                if shift==4 and rate==1 and anchor==phase.M:
                    assert round(before,6)==D("114396.698292")
                if trials:
                    mixed = measured_rates(trials,0,anchor)
                    plain = measured_rates(trials,1,phase.P)
                    options = [("measured ratios",mixed,plain),
                               ("including second halves",measured_rates(trials,0,anchor,stress="late"),
                                measured_rates(trials,1,phase.P,stress="late")),
                               ("worst matched blocks",measured_rates(trials,0,anchor,stress="block"),
                                measured_rates(trials,1,phase.P,stress="block")),
                               ("worst individual slices",measured_rates(trials,0,anchor,stress="slice"),
                                measured_rates(trials,1,phase.P,stress="slice")),
                               ("1% slower",mixed*D("1.01"),plain*D("1.01")),
                               ("1.1% slower",mixed*D("1.011"),plain*D("1.011"))]
                else:
                    options = [(str(r),anchor*(1-r),phase.P*(1-r))
                               for r in map(D,(".01",".02",".05",".10"))]
                for label,m,p in options:
                    after = price(plan,shift,sides,anchor,m,p,boundary)
                    print(label,"ms/step, old and new T4-years, saved, %, speedup",
                          *(round(x,8) for x in (1000*m,1000*p,before,after,before-after,
                                                100*(1-after/before),before/after)))
                    if label=="measured ratios":
                        extra = (318*plan.n+D("1.05")*plan.retries)*684
                        print("Years with 100 ms extra per export",round(after+D(".1")*extra/phase.YEAR,6))
                        if after <= before:
                            print("Break-even extra ms/export",round(1000*(before-after)*phase.YEAR/extra,6))
                        else:
                            print("No export headroom at these rates")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable receipt and cost checks")
    parser = ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--sensitivity",action="store_true")
    mode.add_argument("--attempts",nargs=2,metavar=("HIGH","LOW"))
    parser.add_argument("--grid",nargs=2,metavar=("FOUR","ONE"))
    args = parser.parse_args()
    if args.grid and not args.attempts:
        parser.error("--grid requires the original --attempts for the joint price")
    with localcontext() as ctx:
        ctx.prec = 60
        trials = []
        if args.attempts:
            trials = [replay(name,key) for name,key in zip(("high","low"),args.attempts,strict=True)]
        if args.grid:
            from gfn_grid_timing import replay as grid_replay
            trials.extend(grid_replay(name,key) for name,key in zip(("four","one"),args.grid,strict=True))
        evaluate(trials)
