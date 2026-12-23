"""Test a compact smooth seed set under archived and adverse phase prices."""

from decimal import Decimal as D, localcontext

import gfn_symmetric_budget as budget
import gfn_symmetric_grid as grid


SIZE = 3264
PLAN = budget.Supply((*budget.COUNTS[:-1], 3_600_000), D(".466"), D(1), D(".521"), 393216)
MATCHED = D("114829.67"), D("115966.32")
ADVERSE = D("116104.75"), D("117254.31")
ENDS = (425965851821, 429817112153, 432797311219, 435375432835,
        438235899779, 441841632281, 447513849037, 449751180725)


def compare(base, batches):
    gaps = [budget.carry.MIXED-budget.order.length(d) for d in ENDS]
    print("Minimum gaps", gaps)
    reference_axes = budget.screen.AXES
    assert 2*SIZE < reference_axes and SIZE**2 < budget.screen.lookup.PAIRS
    price = budget.screen_price(base, D(1), batches=batches, axes=SIZE)
    reduced = budget.screen_price(base, D(2*SIZE)/reference_axes, batches=batches, axes=SIZE)
    fees = budget.carry.prices()
    print("Screen at original and scaled overhead", round(price, 9), round(reduced, 9))
    tests = []
    for rate, earlier, peak, adverse in zip((D(1), D(".99")), budget.JOINT, MATCHED, ADVERSE, strict=True):
        years, matched, jobs, retries = budget.quote(
            gaps, price, rate, earlier, fees, supply=PLAN, include_matched=True)
        for name, cost, reference in (("archived", years, earlier), ("peaks", matched, peak)):
            gain = reference-cost
            tests.append(gain > 0)
            print(name, "saving, %, speedup, overhead margin %, saving if scaled",
                  *(round(v, 9) for v in (gain, 100*gain/reference, reference/cost,
                                         100*gain/price, gain+price-reduced)))
        # Worst matched phase ratio times the six-field peak, rounded upward in ms.
        steps = jobs*budget.carry.MIXED+D("1.05")*retries*budget.carry.SPAN
        pessimistic = matched+steps*(D("6.315582325")-D("6.2248931"))/(1000*budget.YEAR)
        all_steps = steps+jobs*budget.carry.PLAIN
        margin = (peak-matched)*budget.YEAR*1_000_000/all_steps
        print("Adverse total, savings, and peak crossover microseconds per step",
              *(round(v, 9) for v in (pessimistic, adverse-pessimistic, margin)))
    print("Four-way gate", all(tests))


def run():
    table = grid.program(SIZE)
    assert grid.digest(table[0]) == "6ca3aaf0d389b9adeb929226bf6c8b54026e46cc87fa5f7aebacfb3db25cbc07"
    base, batches = grid.pricing(*table)
    eligible = grid.primitive(table[0])
    assert grid.digest(eligible) == "7f931c53f916309263845efabff97703dc741652719df58c14ca95217071f778"
    live = grid.census(*table, eligible)
    del eligible
    assert len(live) >= PLAN.counts[-1]
    assert grid.digest(live) == "b21330f944cbb5ecb12e894fa99c301c548b42aa7104daf3800433b9c8cd4c0b"
    assert tuple(live[c-1] for c in PLAN.counts) == ENDS
    budget.covariance()
    budget.sign_checks(live, fresh=True, position_seed=20261222004, supply=PLAN)
    compare(base, batches)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all price and inventory checks")
    with localcontext() as context:
        context.prec = 60
        run()
