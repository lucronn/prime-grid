"""Optimistic lower bills for any fractional mix of the two December search lists."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from itertools import product
import sys

import gfn_inverse_price as prices
from mersenne_guarded_replay import RACE


ARCHIVE = RACE/"common-power"/"folded-lucas"
TOP_PROBABILITY = D(".000006234")
EXP_GAMMA = D("1.781072418")
TARGET = D(".500088250030704")
# Times are rounded down here because this is a lower bound on the bill.
ENGINES = (
    ("paired", D("6.450033047"), D("6.313053087"), D("112353.622917")),
    ("ring", D("6.480088698"), D("6.519932731"), D("113261.546648")),
)


def upper(p):
    """Bound -log(1-p) above using the maximum derivative up to p."""
    assert 0 <= p < 1
    return p/(1-p)


def exception_data():
    """Read only the two exceptional public cohorts and the existing timing receipt."""
    sys.path.insert(0, str(ARCHIVE))
    import grid_inspector_effort as archive

    assert archive.MINIMUM == 332192807 and archive.STEPS == 19575
    assert archive.LIMIT == 450000000 and prices.YEAR == 31557600
    assert D(str(archive.checked_ms()["checked_ms"]))*4096 > D("27401.922130")
    step = D("27.401922130")/(4096*prices.YEAR)
    top = upper(TOP_PROBABILITY)
    years_per_hazard = (14*archive.MINIMUM-archive.STEPS)*step/top
    assert years_per_hazard > 158148

    def cost(p):
        return step*(p-archive.STEPS*(p == archive.CURRENT))

    def cohort(name, limit, lo):
        return archive.parse(archive.refreshed(name).decode(), limit, lo, 95)

    supported = cohort("pm1.csv", 999999999, 1)
    high = cohort("tf77.csv", archive.LIMIT-1, 77)
    assert len(supported) == 4880 and len(high) == 92114
    assert all(b >= 76 and extra for b, extra, _ in supported.values())
    assert all(supported[p] == entry for p, entry in high.items() if entry[1])
    # Outside the top 14, h_G <= cost/rank_floor. Inside, h_G <= top.
    assert cost(999999999)/years_per_hazard < top
    assert D(".577215664") < D(str(archive.GAMMA)) < D(".577215665")
    ratio = EXP_GAMMA*D(".577215665")*76/75
    assert ratio/(1-ratio*top) < D("1.042")
    # At this maximum tariff, all ordinary rows outside the two inspected
    # sets have nonpositive savings at either density.
    for p, bits in ((archive.MINIMUM, 80), (archive.LIMIT, 99)):
        assert (p-archive.STEPS)*step > 164000*upper(EXP_GAMMA*bits/p)
    ordinary = [(p, b) for p, (b, extra, _) in high.items() if not extra and b > 80]
    print("Exceptional extra / ordinary rows, first 14 price floor",
          len(supported), len(ordinary), round(years_per_hazard, 6))
    for model, factor in (("GIMPS", D(1)), ("Mertens", D("1.042"))):
        rows = [(cost(p), factor*cost(p)/years_per_hazard) for p in supported]
        for p, b in ordinary:
            weight = (b-1)/D(".577215664") if model == "GIMPS" else EXP_GAMMA*b
            rows.append((cost(p), upper(weight/p)))
        yield model, factor*top, rows


def discount(rate, free, rows):
    assert 0 < rate <= 164000
    return rate*free+sum(max(0, rate*h-c) for c, h in rows)


def overhead_threshold(target_cost, required, seconds, job_hazard, free, rows):
    """Invert the lower bill on its active linear segment and test both sides."""
    rate = target_cost/required
    for _ in range(8):
        active = [(c, h) for c, h in rows if rate*h > c]
        residual = required-free-sum(h for _, h in active)
        assert residual > 0
        revised = (target_cost-sum(c for c, _ in active))/residual
        if revised == rate:
            break
        rate = revised
    assert abs(required*rate-discount(rate, free, rows)-target_cost) < D("1e-30")
    for sign in (-1, 1):
        nearby = rate+D(sign)/100/(prices.YEAR*job_hazard)
        assert sign*(required*nearby-discount(nearby, free, rows)-target_cost) > 0
    return rate*prices.YEAR*job_hazard-seconds


def controls():
    """For each tiny menu verify the sharp additive discount by enumeration."""
    cases = 0
    for menu in product(((1, 1), (2, 1), (4, 1), (1, 0)), repeat=4):
        for rate in (1, 2, 3):
            best = max(sum(j*(rate*h-c) for j, (c, h) in zip(picks, menu, strict=True))
                       for picks in product((0, 1, 2), repeat=4))
            assert best == 2*discount(rate, 0, menu)
            cases += 1
    print("Exact half-allocation controls", cases)


def study():
    controls()
    with redirect_stdout(None):
        bill = prices.tariff(4, prices.carry.prices())
    assert bill.overhead > D("51851.49")
    assert prices.carry.MIN_STEPS == 332192433
    depth = 83+D("1.25").ln()/D(2).ln()
    probability = EXP_GAMMA*depth/332192806
    hazard = upper(probability)
    models = list(exception_data())
    for name, mixed, plain, reference in ENGINES:
        shift = 10 if plain < mixed else 4
        suffix = shift*prices.carry.L-1
        seconds = ((prices.carry.MIN_STEPS-suffix)*mixed+suffix*plain)/1000
        print(name, "fastest shift, core seconds, favorable GFN p", shift, seconds, probability)
        for law, free, rows in models:
            for score in (TARGET, D(".5")):
                required = -(1-score).ln()
                straight = reference/(-(1-TARGET).ln())
                if law == "Mertens":
                    threshold = overhead_threshold(D(".95")*reference, required, seconds,
                                                   hazard, free, rows)
                    print(name, score, "5% threshold, seconds per job", round(threshold, 6))
                for regime, rate in (("linear", straight),
                                     ("primary", (seconds+D("51851.49"))/prices.YEAR/hazard),
                                     ("core", seconds/prices.YEAR/hazard)):
                    credit = discount(rate, free, rows)
                    floor = rate*required-credit
                    savings = 100*(1-floor/reference)
                    print(law, score, regime, "credit, floor, max saving %",
                          round(credit, 5), round(floor, 5), round(savings, 6))
                    if regime == "primary":
                        assert floor > D(".95")*reference


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable model checks")
    with localcontext() as context:
        context.prec = 50
        study()
