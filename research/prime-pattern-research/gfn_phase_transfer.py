"""Reprice the same selected lists with simultaneous height and two-adic bounds."""

from contextlib import redirect_stdout
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from itertools import product

import gfn_matched_overhead as overhead
import gfn_scalar_sensitivity as timing
import gfn_shift_four as four
import gfn_symmetric_budget as budget
from gfn_bases import YEAR
from gfn_symmetric_carry import L, MIXED, PLAIN, SPAN


M = D(".0062248931")
P = D(".0061468673")
ADVERSE = D(".006315582325")
UPDATED = 683*D(".023203218")+684*D(".004154600")
MICRO = D("1e-6")
HIST = (879313, 961698, 788128, 582943, 258155, 100004, 29759)


def controls():
    # A shortened list may lose some of the valuation discount already charged.
    examples = failures = 0
    for steps in ((0, 0, 0, 0, 0), (3, 3, 4, 4, 5)):
        for n in range(1, len(steps)+1):
            for gap in (-1, 0, 1):
                extremal = sorted(steps, reverse=gap < 0)[:n]
                slope = extremal[-1]
                for flags in product((0, 1), repeat=len(steps)):
                    t = sum(flags)
                    if t > n:
                        continue
                    valuation = sum(a*f for a, f in zip(steps, flags, strict=True))
                    widths = sum(i*f for i, f in enumerate(flags))
                    for price, mixed in ((16, 1), (20, 2)):
                        old_discount = 12*(n-t)+widths
                        physical = price*(n-t)+mixed*widths+gap*valuation
                        fixed = gap*sum(extremal)
                        adjusted = min(price-gap*slope, 12*mixed)
                        assert 12*physical >= 12*fixed+old_discount*adjusted
                        failures += 12*physical < 12*fixed+old_discount*min(price, 12*mixed)
                        examples += 1
    assert failures
    print("Small schedules, failures of separate credits", examples, failures)


@dataclass(frozen=True)
class ListPrice:
    peak: D
    other: D
    n: int
    retries: int
    old_discount: D
    old_price: D
    low: int
    high: int

    def bill(self, m, p, *, width=True):
        gap = m-p
        valuation = self.low if gap >= 0 else self.high
        slope = 0
        if self.low:
            slope = 4 if gap >= 0 else 5
        full = self.other+MIXED*m+PLAIN*p+318*UPDATED
        change = self.n*(MIXED*(m-M)+PLAIN*(p-P))
        change += D("1.05")*self.retries*SPAN*(max(m, p)-M)
        saving = L*gap*valuation
        if width:
            factor = min((full-slope*gap*L)/self.old_price, m/budget.MIXED)
            assert factor > 0
            saving += self.old_discount*factor
        return self.peak+(change-saving)/YEAR


def build(shift, rate, fees):
    if shift == 1:
        bases = [2*d for d in four.disjoint.RANKS]
        plan = budget.FULL
        base, batches, size = 12353, 2, four.disjoint.SIZE
    else:
        bases = [16*d for d in four.ENDS]
        plan = four.PLAN
        base, batches, size = 14086, 3, four.SIZE
    gaps = [budget.carry.HEIGHT-1-budget.order.length(b) for b in bases]
    other = fees[0]-fees[4]
    old = other+MIXED*budget.MIXED+PLAIN*budget.PLAIN+318*budget.BOUNDARY
    with redirect_stdout(None):
        price = budget.screen_price(base, D(1), batches=batches, axes=size)
        _, peak, n, retries = budget.quote(
            gaps, price, rate, budget.JOINT[int(rate < 1)], fees, supply=plan, include_matched=True)
    cap = budget.cycle(n, rate, gaps, old, plan)[1]
    low = high = 0
    if shift == 4:
        low, high = four.valuation_limits(HIST, n)
        assert low == 4*n-HIST[0] and high == 5*n+1_518_301
    result = ListPrice(peak, other, n, retries, old*n-cap, old, low, high)
    print("Shift, rate, jobs, retries, old discount seconds", shift, rate, n, retries,
          round(result.old_discount, 6))
    return result


def crossover(one, shifted, width, surcharge):
    def difference(gap):
        p = M-MICRO*gap
        return shifted.bill(M, p, width=width)+surcharge-one.bill(M, p, width=width)

    left, right = D(0), D(200)
    # Over this range both transfers use the full-job ratio on the same linear piece.
    a, b = difference(left), difference(right)
    assert a > 0 > b
    root = right*a/(a-b)
    assert abs(difference(root)) < D("1e-40")
    assert difference(root-D(".0001")) > 0 > difference(root+D(".0001"))
    return root


def trial_means():
    with redirect_stdout(None):
        timing.trial.pilot.replay("high", timing.PILOT)
        timing.trial.replay("high", timing.SCALAR)
    gaps = []
    for key, name in ((timing.PILOT, "gfn-columns-high"),
                      (timing.SCALAR, "gfn-scalar-transition-high")):
        mixed, plain = timing.incumbent(key, name)
        gaps.append(sum((m[2]-p[2])*1000 for m, p in zip(mixed, plain, strict=True))/4)
    for point, key in timing.trial.budget.PROTECTED.items():
        with redirect_stdout(None):
            mixed, plain = timing.trial.budget.policy.trial.replay(point, key)[0]
        gaps.append(sum((m[1]-p[1])*1000 for m, p in zip(mixed, plain, strict=True))/2)
    print("Order-balanced trial gaps in microseconds", *gaps)
    return gaps


def run():
    controls()
    gaps = trial_means()
    with redirect_stdout(None):
        fees = budget.carry.prices()
        surcharge = 2*sum(overhead.costs())/sum(overhead.ORIGINAL)
    print("Two-key scale surcharge in years", round(surcharge, 9))
    for i, rate in enumerate((D(1), D(".99"))):
        one = build(1, rate, fees)
        shifted = build(4, rate, fees)
        for width in (False, True):
            floor = crossover(one, shifted, width, D(0))
            ceiling = crossover(one, shifted, width, surcharge)
            print("Width credit, crossover fixed and scalable us", width, round(floor, 9), round(ceiling, 9))
        for m, control in ((M, four.PEAK[i]), (ADVERSE, four.ADVERSE[i])):
            for label, row in (("one", one), ("four", shifted)):
                full = row.bill(m, P, width=False)
                cost = row.bill(m, P)
                print("Mixed us, list, full, revised, discount, saving vs full joint, %, speedup",
                      m/MICRO, label, *(round(v, 9) for v in
                      (full, cost, full-cost, control-cost, 100*(1-cost/control), control/cost)))
        premiums = [shifted.bill(M, M-gap*MICRO)-one.bill(M, M-gap*MICRO) for gap in gaps]
        print("Four minus one at balanced gaps, years", *(round(v, 8) for v in premiums))
        print("Stable decision", min(premiums) > 0 or max(premiums)+surcharge < 0)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the simultaneous price checks")
    with localcontext() as context:
        context.prec = 60
        run()
