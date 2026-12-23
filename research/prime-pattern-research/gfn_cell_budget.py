"""Equal-odds budget for disjoint GFN cells with shared fallback places."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from functools import cache
from itertools import product
from math import ceil

import gfn_rounded_budget as prior
import gfn_shift_seven as seven
from gfn_shift_seven import ALPHA, TOTAL, budget, carry


MIXED = D(".0064009265")
PLAIN = prior.phase.P
BOUNDARY = (683*D("23.203218")+684*D("7.853344"))/1000
YEAR = budget.YEAR
RECOVERY = budget.recovery
SCREEN = {4: (14086, 3, 2400), 7: (21466, 5, seven.SIZE)}
DEBIT = RECOVERY.RESIDUAL+budget.TAIL+D("1e-19")


def controls():
    """Exhaust small cell sizes, survivor counts and quotas with two filler orders."""
    cases = trims = short = 0
    for widths, discounts in (((9, 4, 1), (12, 30, 1)), ((4, 6, 0), (8, 6, 0))):
        full = 40
        for sizes in product(range(1, 4), repeat=3):
            for n in range(1, sum(sizes)+1):
                targets = [n*s//sum(sizes) for s in sizes]
                cap = full*n-sum(d*t for d,t in zip(discounts, targets, strict=True))
                for live in product(*(range(c+1) for c in sizes)):
                    kept = [min(t,s) for t,s in zip(targets, live, strict=True)]
                    extra = [i for i in range(3) for _ in range(live[i]-kept[i])]
                    required = [i for i in range(3) for _ in range(kept[i])]
                    excess = sum(discounts[i]*(targets[i]-kept[i]) for i in range(3))
                    for reserve in (extra, extra[::-1]):
                        seats = required+reserve[:n-len(required)]
                        before = len(seats)
                        assert before == min(n, sum(live))
                        while sum(full-discounts[i] for i in seats) > cap:
                            seats.pop()
                        dropped = before-len(seats)
                        assert (dropped-1)*(full-max(discounts)) <= excess
                        assert sum(widths[i] for i in seats) >= (
                            sum(kept[i]*widths[i] for i in range(3))-dropped*max(widths))
                        cases += 1
                        trims += dropped > 0
                        short += sum(live) < n
    assert trims and short
    print("Small cases, trims, shortages", cases, trims, short)


@dataclass(frozen=True)
class Offer:
    jobs: int
    retries: int
    width: int
    blocks: int
    expected_width: D
    trims: D
    missing: D
    gross: D
    score: D


@dataclass(frozen=True)
class Tariff:
    overhead: D
    retry: D
    fixed: D
    screen: D

    def primary(self, mixed):
        return self.overhead+carry.MIXED*mixed+carry.PLAIN*PLAIN

    def price(self, offer, mixed):
        return self.total(offer.jobs, offer.retries, offer.width, offer.blocks, mixed)

    def total(self, jobs, retries, width, blocks, mixed):
        assert PLAIN <= mixed <= MIXED
        discount = mixed*width+carry.L*(mixed-PLAIN)*blocks
        initial = jobs*self.primary(mixed)-discount
        repeat = retries*(self.retry+D("1.05")*carry.SPAN*mixed)
        return self.screen+(initial+repeat+self.fixed)/YEAR


def tariff(shift, fees):
    initial, retry, _, _, old_main, _, terminal = fees
    with redirect_stdout(None):
        old_retry = max(budget.archived_rates()["paired"])
    # Every initial proof pays for all sides. Only terminal retries repeat them.
    overhead = initial-old_main+318*BOUNDARY
    retry += D("1.05")*(BOUNDARY-carry.SPAN*old_retry-3*terminal)
    fixed = D(7200+100*YEAR)+41*(3_045_904+3*terminal)+164*carry.window_price(terminal)
    fixed += D("1.05")*3*terminal*RECOVERY.TERMINAL
    base, batches, size = SCREEN[shift]
    screen = budget.screen_price(base, D(1), batches=batches, axes=size)
    return Tariff(overhead, retry, fixed, screen)


def offer(n, rate, cells, bill):
    # The price and odds bounds apply to this fixed list throughout the rate range.
    maximum = max(c.width for c in cells)
    width = blocks = 0
    deficit = lost_width = max_discount = D(0)
    for c in cells:
        seats = n*c.size//TOTAL
        shortage = budget.order.hinge(seats, ALPHA*c.size, D(1))
        discount = MIXED*c.width+carry.L*(MIXED-PLAIN)*(c.shift-1)
        max_discount = max(max_discount, discount)
        deficit += discount*shortage
        width += c.width*seats
        lost_width += shortage*c.width
        blocks += (c.shift-1)*seats
    minimum = bill.primary(PLAIN)-max_discount
    assert minimum > 0 and sum(c.size for c in cells) == TOTAL
    trims = 1+deficit/minimum
    missing = trims+budget.order.hinge(n, ALPHA*TOTAL, D(1))
    expected_width = width-lost_width-trims*maximum
    span = n*budget.height.SPAN
    assert 0 < expected_width <= width <= span and n <= ALPHA*TOTAL
    p = budget.models.prime_rate(rate)
    miss = (1-p)**n
    fill = 1-missing/n
    gain = (1-(-p*span/(carry.HEIGHT*(1-p))).exp())*expected_width/span
    gross = (1-miss)*fill+miss*gain
    caps = RECOVERY.capacities(n, RECOVERY.MASS)
    delivered, _ = RECOVERY.delivery(n, p, fill, gross, RECOVERY.MASS, caps)
    score = delivered-DEBIT
    return Offer(n, caps[0], width, blocks, expected_width, trims, missing, gross, score)


def quota(rate, cells, bill):
    @cache
    def at(n):
        return offer(n, rate, cells, bill)

    p = budget.models.prime_rate(rate)
    n = int(D(1_654_000)/rate)
    for _ in range(5):
        step = (budget.FLOOR-at(n).score)/(p*(1-p)**n)
        n += int(step.to_integral_value(rounding="ROUND_CEILING"))
    assert at(n-1).score < budget.FLOOR <= at(n).score
    return at(n), at(n-1).score


def timing_gaps():
    """Compare only the original engine in the four phase-matched blocks per run."""
    from gfn_grid_timing import replay

    receipts = (
        (prior.replay, "high", "068a4f8c2f9a480fab1c01fbce3f509b"),
        (prior.replay, "low", "974d89758c774b3aab3c356c9d25d9b6"),
        (replay, "four", "ee5863cbe981492982b8a4ef570c8b1e"),
        (replay, "one", "45b168fcaec44ff0902f03bc5f7c1d2b"),
    )
    gaps = []
    for verify, point, attempt in receipts:
        with redirect_stdout(None):
            trial = verify(point, attempt)
        mixed, plain = trial.rows
        assert trial.passed and len(plain) == 4
        differences = [m[0][0]-p[0][0] for m, p in zip(mixed[:4], plain, strict=True)]
        gaps.append(sum(differences)/4000)
        print("Matched gap in microseconds", point, gaps[-1]*10**6)
    return gaps


def reservation_floor(rate, cells, bill, mixed):
    """Optimistic bound for any reallocation using the same cell shortfall proof."""
    # Round the largest certified survival floor up. Give every member of
    # the capped group the largest possible physical shift.
    fraction = seven.SUPPLY_CEILING
    width = fraction*sum(c.size*c.width for c in cells)
    blocks = fraction*sum(c.size*(18 if c.shift == 7+seven.MASK else c.shift-1)
                          for c in cells)
    p = budget.models.prime_rate(rate)
    q = 1-p
    h = p*budget.height.SPAN/(carry.HEIGHT*q)
    b = p*width/(carry.HEIGHT*q)
    assert p*(1-b) > b*h/2 > 0  # The optimistic score is increasing.

    def upper(n):
        bonus = b*(1-(-h*n).exp())/(h*n)
        return 1-q**n*(1-bonus)-DEBIT

    # The constant bonus b bounds the width chord from above for all n.
    allowed_miss = (1-budget.FLOOR-DEBIT)/(1-b)
    n = ceil(allowed_miss.ln()/q.ln())
    while upper(n) < budget.FLOOR:
        n += 1
    assert upper(n-1) < budget.FLOOR <= upper(n)
    retries, _ = RECOVERY.capacities(n, RECOVERY.MASS)
    print("Optimistic quota, retries, net one below and at quota",
          n, retries, round(upper(n-1), 13), round(upper(n), 13))
    return bill.total(n, retries, width, blocks, mixed)


def comparison(rate, panels, fees, bills, pairs, gaps):
    with redirect_stdout(None):
        previous = prior.phase.build(4, rate, fees)
    sides = prior.order.savings(pairs, 4, "gates", previous.n, fees[-1])
    chosen = {}
    for shift in (4, 7):
        item, below = quota(rate, panels[shift], bills[shift])
        chosen[shift] = item
        print("Shift, density, jobs, retries, reserved width and blocks", shift, rate,
              item.jobs, item.retries, item.width, item.blocks)
        print("Expected width lower, trims and missing upper", round(item.expected_width, 3),
              round(item.trims, 6), round(item.missing, 6))
        print("Gross at quota, net one below and at quota", round(item.gross, 13),
              round(below, 13), round(item.score, 13))

    def prices(mixed):
        old = prior.price(previous, 4, sides, mixed, mixed, PLAIN, BOUNDARY)
        return old, *(bills[s].price(chosen[s], mixed) for s in (4, 7))

    for mixed in (PLAIN, prior.phase.M, MIXED):
        old, revised, new = prices(mixed)
        print("Mixed ms, old four, new four, seven, savings against both",
              *(round(x, 8) for x in (mixed*1000, old, revised, new, old-new, revised-new)))
    if rate == 1:
        assert round(old, 6) == D("117183.784237")
    print("Peak scenario jobs saved, % time saved, speedup, passed",
          previous.n-chosen[7].jobs, round(100*(1-new/old), 8), round(old/new, 8),
          previous.n > chosen[7].jobs and min(old, revised) > new)
    # Both cell invoices are affine in the mixed rate at the fixed quotas.
    _, control, test = prices(PLAIN)
    if control < test and revised > new:
        root = PLAIN+(MIXED-PLAIN)*(test-control)/(test-control+revised-new)
        _, a, b = prices(root)
        assert abs(a-b) < D("1e-45")
        print("Cell crossover mixed ms, gap us", round(root*1000, 8), round((root-PLAIN)*10**6, 6))
        if gaps:
            print("Matched runs above crossover", sum(PLAIN+gap > root for gap in gaps))
            mean = sum(gaps)/len(gaps)
            assert 0 <= mean <= MIXED-PLAIN
            old_mean, four_mean, seven_mean = prices(PLAIN+mean)
            print("Pooled gap us, old four, new four, seven at fixed plain rate",
                  *(round(v, 8) for v in (mean*10**6, old_mean, four_mean, seven_mean)))
            lower = reservation_floor(rate, panels[7], bills[7], PLAIN+mean)
            print("Reservation cost floor and excess over old four in T4-years",
                  round(lower, 8), round(lower-old_mean, 8))
            assert lower < seven_mean
    for penalty in (D(".001"), D(".002"), D(".003")):
        stress, _ = quota(rate*(1-penalty), panels[7], bills[7])
        after = bills[7].price(stress, MIXED)
        print("Relative density loss, jobs, years, saving vs old", penalty, stress.jobs,
              round(after, 6), round(old-after, 6))


def evaluate(panels, gaps=()):
    controls()
    with redirect_stdout(None):
        fees = carry.prices()
        _, pairs = prior.order.axis_histograms(4)
    bills = {s:tariff(s, fees) for s in (4, 7)}
    print("Tariffs", bills)
    for rate in (D(1), D(".99")):
        comparison(rate, panels, fees, bills, pairs, gaps)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--timings", action="store_true", help="replay four local T4 receipts")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("enable verification before pricing")
    with localcontext() as context:
        context.prec = 60
        gaps = timing_gaps() if args.timings else ()
        evaluate(seven.run(), gaps)
