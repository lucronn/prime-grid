"""Conditional square-family depth and late-screen prices at nominal yield.

Run without arguments in the environment for gfn_family_square_cost.py.
The 84-bit stock bound covers every shallower cutoff on the same realization.
This reuses the modeled rates, shortage and proof charges, with no device credit.
"""

from contextlib import redirect_stdout
from dataclasses import dataclass, replace
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from math import ceil

from flint import ctx

import gfn_family_square_cost as square


YEAR = square.YEAR  # milliseconds
REFERENCE = F(square.CONTROLS[D(1)])
TARGET = D(".500089126765061")
RAW = 1000*F(square.menu.SCREEN_SECONDS)
SETUP = 1000*F(square.menu.BATCH_SECONDS)
RESERVES = F(25, 16)


@dataclass(frozen=True)
class Point:
    bits: D
    plan: square.menu.grid.depth.Plan
    base: F  # T4-years excluding late windows and their setup

    @property
    def late(self):
        return self.plan.windows - square.menu.EARLY

    def cost(self, raw_ms, setup_ms):
        batches = (self.late+63)//64
        return self.base + (self.late*RESERVES*raw_ms + batches*setup_ms)/YEAR

    def raw_limit(self, budget):
        return (budget-self.cost(0, SETUP))*YEAR/(self.late*RESERVES)

    def multiplier_limit(self, budget):
        return (budget-self.base)/(self.cost(RAW, SETUP)-self.base)


def depth_grid(groups, fees, *, shortage=D(2)):
    # The larger progression step spans 45 bits per window. Check the
    # first whole window count reaching each requested sixteenth of a bit.
    points = []
    for tick in range(80*16, 84*16+1):
        power = 1 << (tick-45*16)
        windows = ceil(D(power)**(D(1)/16))
        assert (windows-1)**16 < power <= windows**16
        bits = square.menu.grid.BITS(2*windows)
        assert abs(bits-D(tick)/16) < D("5e-11")
        with redirect_stdout(None):
            plan = square.crossing(D(1), windows, shortage)
        fixed, late = square.charges(plan, fees)
        primary, steps = square.most_expensive(groups, plan.jobs, square.RATE)
        point = Point(bits, plan, (fixed+primary+steps*square.RATE)/YEAR)
        assert point.cost(RAW, SETUP)-point.base == late/YEAR
        assert plan.score >= TARGET
        points.append(point)
    assert len(points) == 65
    return points


def check_anchors(points):
    # Both published physical depths, their adjacent quota crossings and
    # the original whole-charge stress prices including every partial batch.
    anchors = [
        (221_344_105_800, 1_582_314, 3_152_039, ("92861.967267", "93266.864472", "93671.761677")),
        (442_688_211_600, 1_563_406, 3_114_463, ("92574.928450", "93384.845658", "94194.762866")),
    ]
    for windows, jobs, grants, prices in anchors:
        row, = (r for r in points if r.plan.windows == windows)
        assert (row.plan.jobs, row.plan.grants) == (jobs, grants)
        p = square.grid.PROBABILITY*row.bits
        assert square.delivery(jobs-1, p, D(2), windows)[0] < TARGET
        for h, price in zip(square.SCREENS, prices, strict=True):
            assert round(row.cost(h*RAW, h*SETUP), 6) == F(price)
        print("Rechecked bits, jobs, grants, prices", round(row.bits, 4), jobs, grants, *prices)


def depth_regret(points, groups, fees):
    """Upper bound vs any integer cutoff from 80 to 84 bits under the same policy.

    Adapt the job floor and chord argument of gfn_discovery_fingerprint_optimum.py.
    It applies to the worst-list price at fixed mixed rate and the inherited
    grant schedule. All tested nonnegative late rates have setup below 2 s.
    """
    first, last = points[0], points[-1]
    assert abs(first.bits-80) < D("1e-50") and abs(last.bits-84) < D("1e-50")
    # The delivery floor and the interpolation of endpoint quotas are both
    # affine in 1/b. Nine jobs suffice to cover their gap throughout.
    for row in (first, last):
        floor = square.menu.grid.job_floor(TARGET, row.bits)
        assert 0 < row.plan.jobs-floor < 9

    # Adding the most expensive remaining class gives decreasing increments.
    # The unrounded retry root is affine plus a square root of an affine
    # function (gfn_aligned_octet_frontier.retry_counts). Its chord can lose
    # one grant to rounding. Bound its slope even nine jobs below the range.
    pool = square.RECOVERY.pool
    p = 1-(-pool.ONE).exp()
    z = -pool.RISK.ln()
    slope = (318*p+318*z*p/(2*z*p*318*(last.plan.jobs-9)).sqrt())/(1-p)
    assert 0 < slope < 2
    empty = replace(first.plan, jobs=0, grants=0)
    fixed = square.charges(empty, fees)[0]
    grant = square.charges(replace(empty, grants=1), fees)[0]-fixed
    job = square.charges(replace(empty, jobs=1), fees)[0]-fixed
    job += max(base+steps*square.RATE for base, steps, _ in groups)
    assert grant > 0 and job > 0
    shortfall = (9*(job+2*grant)+grant)/YEAR

    # The continuous chord plus the screen price is A/b+C*2^(b−45)+D.
    # At an interior optimum C*ln(2)*2^(b−45)=A/b². This bounds the
    # curvature to the nearest grid point. Both endpoints are represented.
    scale = (first.base-last.base)/(F(1, 80)-F(1, 84))
    excess = F(0)
    previous = first.bits
    for row in points:
        assert 0 <= row.bits-previous < D(".0625000001")
        chord = first.base+scale*(1/F(row.bits)-F(1, 80))
        excess = max(excess, row.base-chord)
        previous = row.bits
    step = F(".0312500001")
    assert D(2).ln() < D(".694") and D(2)**D(".0312500001") < D("1.022")
    curvature = scale*(F(2, 80**3)+F(".694")*F("1.022")/80**2)
    # Batch rounding adds at most one setup fee at the chosen grid point.
    gap = shortfall + excess + curvature*step**2/2 + F(2000, YEAR)
    assert 0 < gap < 1
    print("Grid gap bound, T4-years for setup <= 2 s", ceil(gap*10**6)/10**6)


def report(points):
    print("Raw ms, setup ms/64, bits, windows, jobs, grants, years, saved years, saved %")
    cases = [(RAW*h, SETUP*h) for h in map(F, ("0", ".5", ".75", "1", "1.25", "1.5", "1.75", "2", "3"))]
    # Sensitivities from gfn_family_square_dag.md. These are estimates.
    cases.extend((F(ms), SETUP) for ms in ("88.56", "91.21", "104.83", "109.85"))
    for raw, setup in cases:
        assert 0 <= setup <= 2000
        winner = min(points, key=lambda r: r.cost(raw, setup))
        plan = winner.plan
        bill = winner.cost(raw, setup)
        saved = REFERENCE-bill
        print(float(raw), float(setup), round(winner.bits, 4), plan.windows,
              plan.jobs, plan.grants, *(round(float(v), 6) for v in (bill, saved, 100*saved/REFERENCE)))
    print("Saved %, fixed-setup raw limit ms, bits, whole-charge factor limit, bits")
    for percent in map(F, ("0", ".1", ".25", ".5", ".75", "1", "1.5")):
        budget = REFERENCE*(1-percent/100)
        raw, raw_bits = max((r.raw_limit(budget), r.bits) for r in points)
        factor, factor_bits = max((r.multiplier_limit(budget), r.bits) for r in points)
        print(float(percent), round(float(raw), 9), round(raw_bits, 4),
              round(float(factor), 9), round(factor_bits, 4))


def main():
    rows, columns = square.geometry()
    low, high, terminal = square.proof(rows, columns)
    classes, lower, upper = square.census(rows, columns, low, high)
    square.spans(classes, lower, upper)
    suffix = square.N-1
    fees = square.overheads({2: (lower-suffix, upper-suffix, suffix)}, terminal)
    groups = square.coefficients(classes)
    points = depth_grid(groups, fees)
    check_anchors(points)
    depth_regret(points, groups, fees)
    report(points)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all accounting checks")
    with localcontext() as context, ctx.workprec(224):
        context.prec = 60
        main()
