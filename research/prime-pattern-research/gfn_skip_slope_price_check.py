"""Adversarial controls for paired-rate transfer and an optional smaller retry pool."""

from contextlib import redirect_stdout
from dataclasses import replace
from decimal import ROUND_CEILING, localcontext
from fractions import Fraction as F
from itertools import product

from flint import arb, ctx

import gfn_skip_slope_price as price
import gfn_wave_dispatch_risk as risk
from gfn_checks import lengths
from gfn_wave_final_audit import late_limits
from gfn_wave_valuation import upper_blocks


def geometry():
    span = 1 << 20
    lower = price.carry.MIN_STEPS-price.dispatch.checks.stream.old.MAX_EXTRA
    upper = price.carry.HEIGHT-2
    pivot = 317*span
    assert 316*span+1537 < lower < pivot < upper < 318*span
    assert price.PLAIN.width == 1537 and price.SPAN == span
    # Split an over-short tail even when the previous full span must be reused.
    totals = (lower, pivot-2, pivot-1, pivot, *range(pivot+1, pivot+1539), upper)
    ratios = set()
    for total in totals:
        sizes = tuple(lengths(total, 1537))
        assert sizes[:316] == (span,)*316 and sum(sizes) == total
        assert len(sizes) == (total+span-1)//span
        for shift in range(4, 11):
            mixed = total-(shift*8*span-1)
            full, remainder = divmod(mixed, span)
            assert 0 < mixed < 316*span
            touched = full+int(remainder != 0)
            intercept = touched+8*(shift-1)
            slow = len(sizes)-full
            assert intercept in (309, 310) and slow <= 8*shift+1
            assert slow == 8*shift+int(total % span not in (0, span-1))
            ratios.add((intercept, slow-8*shift))
    assert len(ratios) == 4
    print("Shift and tail controls", len(totals)*7)


def exhaustive(plan, slow, rates):
    """Direct nanosecond charges for each length, valuation, geometry and retry count."""
    x, y, draw, export = rates
    m = 57_710_212_359+662*draw+663*export
    p = 51_766_796_169+683*draw+684*export
    t = 58_055_970_836+683*draw+684*export
    fixed = F(plan.bill.fixed)+4*86400+31557600*F(plan.bill.screen)
    per_job = F(plan.bill.overhead)-F("24906.123926344")-2*F("79.275456026")
    retry = F(plan.bill.retry)-F("1.05")*F("79.275456026")
    candidates = []
    for jobs in range(plan.jobs+1):
        width = max(0, plan.width-320000000*(plan.jobs-jobs))
        worst = 0
        for blocks in range(3*jobs, min(9*jobs, plan.high)+1):
            first = 324804230*jobs-width-8388608*blocks
            second = 8388607*jobs+8388608*blocks
            steps = first*x+second*y
            for long_count in range(jobs+1):
                checks = 309*jobs-8*blocks+long_count
                work = steps+checks*m+(316*jobs-checks)*p+2*jobs*t
                worst = max(worst, work)
        candidates.append(jobs*per_job+F(worst, 10**9))
    fast = 1048576*x+m
    # A crossing can end with a single slow step or a single fast one.
    other = max(1048576*y+t, 1048575*x+y+m, x+1048575*y+m)
    spend = max((plan.retries-i)*fast+i*other for i in range(slow+1))
    return (fixed+max(candidates)+plan.retries*retry+F(105*spend, 10**11))/31557600


def controls(plan):
    tested = 0
    for width, high in ((0, 51), (5*price.P//2, 91), (5*price.P, 108), (11*price.P, 152)):
        toy = replace(plan, jobs=17, low=51, high=high, width=width, retries=9)
        bills = tuple(price.envelopes(toy, 5))
        phases = ((6_480_000, 6_480_000), (6_480_000, 6_485_000), (6_480_000, 6_485_100),
                  (6_480_000, 6_520_000), (6_520_000, 6_480_000), (6_480_000, 1))
        boundaries = ((0, 0), (23_203_218, 7_853_344), (283_019_818, 0),
                      (0, 283_019_819), (200_000_000, 200_000_000))
        for steps, fees in product(phases, boundaries):
            rates = (*steps, *fees)
            expected = exhaustive(toy, 5, rates)
            actual = price.years(bills, tuple(F(r, 10**6) for r in rates))
            assert actual == expected, (width, high, rates)
            tested += 1
    print("Exhaustive 17-job prices", tested)


def smaller_pool(plans):
    """Charge a complete extra slow tail against the existing unspent risk margin."""
    with redirect_stdout(None):
        risk.study()
        groups = late_limits()
    assert len(groups) == 6 and risk.RESERVED == 287
    mean = risk.recovery.pool.ONE
    hazard = arb(str(mean))
    # Both validated alarm ceilings are below the old cubic overload cap.
    incident = 1-(-hazard).exp()+hazard**3/6
    for plan in plans:
        def originals(k):
            return 9*k+8*upper_blocks(k, groups)

        assert upper_blocks(plan.jobs, groups) == plan.high
        demand = originals(plan.jobs)*(mean.exp()-1)
        slow = int(demand.to_integral_value(rounding=ROUND_CEILING))+10000
        (_, previous), rows = price.dispatch.checkpoints(plan.jobs)
        assert risk.recovery.TERMINAL < slow < previous
        tails = []
        for k, _, _ in rows:
            count = originals(k)
            assert count <= 81*k
            tail = risk.bernstein(count, slow, incident)
            assert tail < arb("1e-39")
            tails.append(tail)
        assert len(tails) == 13 and all(t < tails[0] for t in tails[1:])
        base = price.years(tuple(price.envelopes(plan, previous)), price.REFERENCE)
        reduced = price.years(tuple(price.envelopes(plan, slow)), price.REFERENCE)
        print("Density, slow originals, old and new caps, tail bound, T4-years saved",
              plan.density, originals(plan.jobs), previous, slow, tails[0].str(9),
              f"{base-reduced:.9f}")


def paired_controls():
    import gfn_skip_slope_replay as worker
    from gfn_skip_interval_fixtures import exponent_head, fixture, kernels

    reader = worker.parser
    kernel_lines, entries = kernels(None, reader)
    raw, verified = [], []
    with redirect_stdout(None):
        for point in ("one", "four"):
            bits = f"{exponent_head(point):b}"
            report = fixture(point, bits, kernel_lines, "".join(entries), reader)
            run = reader.measurements(point, report, bits)
            parsed = price.timing.audit(report["trial"], trial_seconds=report["trial_seconds"])
            assert parsed.passed and worker.baseline.interval.evaluate(run)
            price.paired_gate([parsed], [run])
            raw.append(parsed)
            verified.append(run)
        price.paired_gate(raw, verified)
        for charge in (5000, 7):
            altered = replace(raw[0], bridges=(F(charge), F(1)))
            control = replace(verified[0], bridge=(charge, 1)) if charge == 5000 else verified[0]
            try:
                price.paired_gate([altered], [control])
            except ValueError as error:
                assert ("campaign price" if charge == 5000 else "rates disagree") in str(error)
            else:
                raise AssertionError("unaffordable or mismatched bridge was accepted")
    print("Both individual and pooled synthetic gates passed, two damaged transfers rejected")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable validation controls")
    with localcontext() as context, ctx.workprec(256):
        context.prec = 60
        geometry()
        plans = price.cost._plans()[1]
        controls(plans[0])
        smaller_pool(plans)
        paired_controls()
