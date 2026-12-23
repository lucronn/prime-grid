"""Bounds on shared screen strikes and on the price of extra GFN inventory."""

from decimal import Decimal as D, ROUND_CEILING, localcontext
from fractions import Fraction
from itertools import product
from math import prod

from flint import arb, ctx

from gfn_discovery_headroom42 import BASE, WINDOWS, blocks, prefix
from gfn_discovery_parity_grid import LOW, N
from gfn_discovery_parity_price import small_powers
from gfn_discovery_parity_tariff import MARGIN, YEAR
from gfn_discovery_resident_price import baseline


ORIGINAL = 5_801_814
OUTSIDE = 8_419_276
FAMILIES = 873_821
BEYOND_RANGE = 23_267


def cyclic_controls():
    """Sum private coordinates explicitly after collapsing the shared product."""
    panels = exceptions = 0
    for k in range(2, 8):
        for sign, left, right in product(range(2), repeat=3):
            for a, b in product(range(2*k), repeat=2):
                different = same = 0
                for t in range(k):
                    common = 2*t+sign
                    l = sum((common+2*u+left+a) % (2*k) == k for u in range(k))
                    r = sum((common+2*v+right+b) % (2*k) == k for v in range(k))
                    different += l*r
                    same += (common+a) % (2*k) == k and (common+b) % (2*k) == k
                compatible = (sign+left+a-k) % 2 == (sign+right+b-k) % 2 == 0
                assert different == k*compatible  # denominator k^3
                assert same == int(a == b and (sign+a-k) % 2 == 0)  # denominator k
                exceptions += same > 0
                panels += 1
    assert exceptions > 0
    print("Cyclic panels, cases exceeding independent bound for identical sets", panels, exceptions)


def transfer():
    assert 2*N == 1 << 22 and 652 < 1 << 10
    for bits in (70, 76, 82):
        minimum = 1 << (bits-22)
        # Sum 1/k^2 over all integers from minimum, including nonprime moduli.
        distinct = Fraction(OUTSIDE*ORIGINAL, minimum-1)
        coincident = Fraction(OUTSIDE*61*(10*N//bits), minimum)
        total = distinct+coincident
        print("Cut, different sets, same set, total",
              bits, float(distinct), float(coincident), float(total))
    assert total < Fraction(1, 100)


def phase_price(e):
    """Lower bound the two-phase price at the strip's smallest allowed base."""
    power = (N-2)*arb(LOW).log()+2*arb(e).log()-arb(2*prod(small_powers(e))).log()
    steps = int((power/arb(2).log()).floor().unique_fmpz())
    plain = N*((e & -e).bit_length()-1)-1
    mixed = steps-plain
    assert mixed >= prefix.STEPS[0] and plain >= prefix.STEPS[1]
    return mixed*blocks.RATES[0]+plain*blocks.RATES[1], mixed, plain


def floors():
    prices = {e: phase_price(e)[0] for e in range(440, 653, 2) if e % 3}
    assert len(prices) == 72
    assert min(prices, key=prices.get) == 512
    inner = [e for e in prices if 458 <= e <= 638 and e != 512]
    outer = [e for e in prices if e < 458 or e > 638]
    best_inner = min(inner, key=prices.get)
    best_outer = min(outer, key=prices.get)
    assert prices[512] < prices[best_outer] < prices[best_inner]
    print("Best multiplier and phases", 512, *phase_price(512))
    print("Next floors outside and inside old range", best_outer, best_inner)
    return prices[512], prices[best_outer], prices[best_inner]


def matched(rate, target):
    """Start at a necessary gross-odds bound and check every subsequent quota."""
    grid = blocks.depth.GRID
    debit = grid.DEBIT+D(3)/((WINDOWS << 22)-1)
    p = grid.PROBABILITY*rate*blocks.depth.depth(WINDOWS)
    start = int(((1-target-debit).ln()/(1-p).ln()).to_integral_value(rounding=ROUND_CEILING))
    assert 1-(1-p)**(start-1)-debit < target <= 1-(1-p)**start-debit
    for jobs in range(start, BASE+1):
        score, grants = blocks.delivery(jobs, rate, WINDOWS)
        if score >= target:
            print("Rate, gross minimum, jobs, grants, score", round(rate, 10),
                  start, jobs, grants, round(score, 15))
            return jobs, grants, score
    raise AssertionError("Missing crossing")


def early_case(plan):
    jobs, grants, _ = plan
    return blocks.depth.budget(D(1), jobs, grants, prefix.EARLY, prefix.FEES)


def shortening(original, shorter, unit):
    # Retain every old rank cutoff, reducing just the last block capacity.
    assert original[0]//blocks.BLOCK == shorter[0]//blocks.BLOCK

    def bill(plan):
        return blocks.bill(early_case(plan), (plan[0]*unit,)*2, prefix.STEPS, extra=True)

    drops = [a-b for a, b in zip(bill(original), bill(shorter), strict=True)]
    print("Minimum original bill reductions", *(round(x, 9) for x in drops))
    return min(drops)


def price():
    unit, outside, inside = floors()
    min_bits = int((N*arb(LOW).log()/arb(2).log()).floor().unique_fmpz())+1
    assert min_bits == 332_192_807
    target = blocks.delivery(BASE, D(1), WINDOWS)[0]
    original = matched(D(1), target)
    assert original[:2] == (BASE, 3_169_437)
    case, bills = baseline(D(1))
    assert case == early_case(original) and round(max(bills), 6) == D("95750.485438")
    p = blocks.depth.GRID.PROBABILITY*blocks.depth.depth(WINDOWS)
    print("Reciprocal probability, gross, net, net with 1% lower yield",
          round(1/p, 6), round(1-(1-p)**BASE, 12), round(target, 15),
          round(blocks.delivery(BASE, D(".99"), WINDOWS)[0], 12))
    # Existing 42-bit survivors are a subset of the measured 41-bit list.
    shorter = matched(D(blocks.HEIGHT)/332_825_253, target)
    best = matched(D(blocks.HEIGHT)/min_bits, target)
    control = max(bills)-shortening(original, shorter, unit)
    late = WINDOWS-prefix.EARLY
    early = case.screen*MARGIN
    timed = late*D(".086546788")*MARGIN**2/YEAR
    setup = ((late+63)//64)*D(".353919623")/YEAR
    second = early+timed+setup
    print("Second full screen, early, late, setup, total",
          *(round(x, 9) for x in (early, timed, setup, second)))
    for label, old, plan in (("flat", max(bills), original), ("inverse", control, best)):
        jobs, grants, score = plan
        extra = jobs-FAMILIES-BEYOND_RANGE
        assert extra > 0
        floor = FAMILIES*unit+BEYOND_RANGE*outside+extra*inside
        for name, work in (("unlimited", jobs*unit), ("capped", floor)):
            cost = prefix.costs(D(1), WINDOWS, jobs, grants, score, (work, work), True)[0]
            saving = old-cost
            allowed = 1000*saving*YEAR/(late*MARGIN**2)
            assert 0 < saving < second
            print(label, name, "old ceiling, new floor, saving, %, speedup, % reuse, ms/window",
                  *(round(x, 9) for x in (old, cost, saving, 100*saving/old,
                                          old/cost, 100*(1-saving/second), allowed)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable cyclic and price checks")
    with localcontext() as decimal, ctx.workprec(224):
        decimal.prec = 60
        cyclic_controls()
        transfer()
        price()
