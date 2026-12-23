"""Retune the two individual direct checks against the fixed four-span trial."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from math import ceil, isqrt

from flint import ctx

import gfn_family_link_replay as replay
from gfn_family_link_price import LocalRates
from gfn_family_link_replay import NS, YEAR, campaign, prior
from gfn_family_shared import ALONE, STOP, shape
from gfn_family_spacing import BASE, COMMON, CUT, FIRST, SPAN, price, tune
from gfn_joint_rows import maximum_correction
from gfn_warp_checks import geometric, runs


START = ceil(F(SPAN, 683))
GROUPS = COMMON // 4


def charge(rates, check):
    """Reprice the arithmetic inside the existing integration and exit schedule."""
    return price(check).cost - check.loaded + rates.loaded(check)


def retune(rates):
    """Minimize over all admissible integer spacings and both cache lengths."""
    ceiling = charge(rates, tune(ALONE))
    # Each direct row must perform at least width-1 squares.
    assert (SPAN-1)//(START-1) >= 683 > (SPAN-1)//START
    assert 10*NS + 2*(STOP-1)*rates.square > ceiling
    best = None
    tested = 0
    for width in range(START, STOP):
        first, n, shift = shape(width)
        if first < 29:
            continue
        tested += 1
        tops = [maximum_correction(width, k, first, n).bit_length()-1 for k in (0, 1)]
        assert min(tops) >= width and tops[1] >= shift
        # The correction initializes both scans. Each seed costs a product.
        # First drop both caches, including their injections, for a lower bound.
        squares = n-1 + sum(tops)
        products = 2*n-1 + 2
        lower = charge(rates, geometric(width, (), squares, products, n+2))
        if lower > ceiling:
            continue
        caches = []
        for length in (width, width-1):
            _, run, count = min(((r-1)*rates.square + p*rates.product, r, p)
                                for r, p, _ in runs(length))
            squares += run-1
            products += count
            caches.append(run)
        check = geometric(width, tuple(caches), squares, products, n+2)
        cost = charge(rates, check)
        if best is None or cost < best[0]:
            best = cost, check
            ceiling = min(ceiling, cost)
    assert tested == 6592 and best[0] <= ceiling
    return best


def audit(rates, target):
    """Separate bound, explicit correction recurrence and all surviving caches."""
    square, product = rates.square, rates.product
    builds = [0]*STOP
    for r in range(2, STOP):
        builds[r] = builds[r//2] + 1 + r%2

    def cache_cost(length, r):
        copies, tail = divmod(length, r)
        return (r-1)*square + (builds[r]+copies+tail)*product

    winners = []
    for w in range(START, STOP):
        n, rem = divmod(SPAN-1, w)
        a = rem+1
        if a < 29:
            continue
        exits = (a+32)//33 + n*((w+32)//33) - (SPAN+32)//33
        extra = max(0, a-1552)*(replay.menu.MIXED-prior.RATE)*10**6
        fee = 10*NS + 3*rates.compare + 2_000_000*exits + extra
        fee += (n+1)*34_324_597 + (n+2)*(12_853_344+rates.convert)
        fee += (n-1)*square + (2*n+1)*product
        # C0 >= n*2^w and C1 >= 2^(w+n-1). For each cache length r,
        # (r-1)S + floor((w-1)/r)P >= 2 sqrt((w-1)SP) - S - P.
        min_squares = 2*w+n-2+n.bit_length()
        min_cache = isqrt(4*(w-1)*square*product) - square - product
        if fee + min_squares*square + 2*min_cache > target:
            continue
        local = weighted = (1 << a) - 1
        word = (1 << w) - 1
        for _ in range(n):
            local += word
            weighted = 2*weighted + word
        scan = local.bit_length()+weighted.bit_length()-2
        assert scan >= min_squares
        fee += scan*square
        caches = []
        for length in (w, w-1):
            amount, run = min((cache_cost(length, r), r) for r in range(1, length+1))
            fee += amount
            caches.append(run)
        assert fee >= target
        if fee == target:
            winners.append((w, tuple(caches)))
    return winners


def compare(mode, prices, scan, policies, keys, groups, table):
    rates = LocalRates(*prices)
    best, check = retune(rates)
    assert audit(rates, best) == [(check.width, check.runs)]
    saved = charge(rates, BASE) - best
    print(mode, "width, first, caches, squares, products, draws, exports, price and saving ns",
          check.width, price(check).first, check.runs, check.squares, check.products,
          check.exports-1, check.exports, best, saved)

    classes, retry, credit = replay.span_costs(prices, scan)
    assert retry == rates.retry() and list(classes.values()) == list(rates.classes())
    reduced = replay.selection(keys, groups, table, classes)[0]
    retry_delta = F(21*(retry-58_055_971_000), 20*YEAR)
    margins = []
    for density, base in campaign.fees.PLANS.items():
        plans = [policies[density, rate, 4] for rate in (1, D("1.05"))]
        quotas = {base.jobs} | {p.jobs for p in plans}
        work = campaign.sum_by_quota(reduced, groups, density, quotas)
        # All classes receive the same credit on 298 full mixed spans. The
        # maximizing list and each deadline therefore retain their ordering.
        legacy = campaign.tariff(base, work[base.jobs], F(1)) + base.grants*retry_delta
        control = legacy - F(COMMON*base.jobs*saved, YEAR)
        for label, plan in zip(("nominal", "higher"), plans, strict=True):
            assert plan.score >= base.score-D("1e-15") and plan.before < base.score+D("1e-15")
            count = GROUPS*plan.jobs
            cost = campaign.tariff(plan, work[plan.jobs], F(1)) + plan.grants*retry_delta
            reserve = 121*plan.grants + 3*86400 + (plan.slots+1)*2_400_000
            keep = cost + F(reserve*NS-count*credit, YEAR)
            release = (82-2*plan.earlier)*F(campaign.group.pair.ORDINARY)/31_557_600
            grouped = keep - release
            # The separate decimal bill already charges recovery and proof.
            # Update just the paid checks and the four-span verification fee.
            audit_bill = F(campaign.four.cost(plan, work[plan.jobs], F(1)))
            audit_bill += plan.grants*retry_delta - F(count*(credit-campaign.four.group_ns()), YEAR)
            assert abs(grouped-audit_bill) < F(1, 10**42)
            if density == 1 and label == "nominal":
                bounds = replay.estimate.price(rates, scan)
                assert bounds.individual[0] <= legacy <= bounds.individual[1]
                assert bounds.grouped[0] <= grouped <= bounds.grouped[1]
            room = min(control, F(campaign.CONTROLS[density])) - keep
            spare = room*YEAR/count
            slowdown = 100*spare/(4*(SPAN-100)*prior.RATE*10**6)
            gains = (legacy-control, control, grouped, keep, control-grouped,
                     100*(control-grouped)/control, room, spare/NS, slowdown)
            print(mode, density, label, "individual saving, control, grouped, retained, matched,"
                  " matched %, retained margin, s/group, slowdown %",
                  *(f"{float(x):.9f}" for x in gains))
            margins.append((room, spare/NS, slowdown))
    return margins


def main():
    scenarios, scan = replay.recount()
    with redirect_stdout(None):
        table = campaign.fees.check_counts()
        policies = campaign.cases()
    keys, groups = campaign.fees.inventory()
    assert len(keys) == 3_603_715 and COMMON == 298 and CUT == 33 and FIRST == 1552
    margins = []
    for mode, prices in scenarios.items():
        margins.extend(compare(mode, prices, scan, policies, keys, groups, table))
    assert len(margins) == 18
    print("Weakest retained margins", *(float(x) for x in map(min, zip(*margins))))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    with localcontext() as context, ctx.workprec(224):
        context.prec = 65
        main()
