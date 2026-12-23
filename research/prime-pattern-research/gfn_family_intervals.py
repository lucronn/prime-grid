"""Price the existing primary verification schedule at its actual class caps."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from math import ceil

from flint import ctx
import numpy as np

import gfn_family_distinct as prior
from gfn_checks import lengths, SPAN
from gfn_discovery import MIXED, PLAIN
from gfn_discovery_direct_budget import DRAW, EXPORT
from gfn_discovery_parity_price import overheads
from gfn_family_distinct import coverage, menu, PLANS, WINDOWS
from gfn_guarantee import cap
from gfn_rectangular_stream import SQUARE, PRODUCT, CONVERT, COMPARE, RATES, SECOND
from gfn_warp_checks import inherited
from mersenne_direct_checks import plan as row_plan

LOW = 332_192_429
HIGH = 332_824_911
TAIL = HIGH - 317*SPAN
OLD_CHECK_NS = 18_352_539_048_000
YEAR = menu.YEAR
RESTORE = F("160.2131")
TICK = menu.TICK


def boundary(reserve):
    _, publication, _, redraw = prior.TARIFF
    return max(F(DRAW)+reserve, redraw), max(F(EXPORT)+reserve, publication)


def plain_cap(length):
    """Direct-row upper charge, rounding each right side up to a nanosecond."""
    n = (length-1)//PLAIN
    price = 10*SECOND + (n+2)*CONVERT + 3*COMPARE + PRODUCT
    for k in range(2):
        price += (n-1)*(k*SQUARE+PRODUCT)
        _, squares, products = row_plan(PLAIN, k, PLAIN+k*n)
        weight = 2*(squares-PLAIN+1)+3*products
        price += (PLAIN-1)*SQUARE + ceil(weight*max(F(SQUARE, 2), F(PRODUCT, 3)))
    return price


def check_counts():
    """Rebuild the incumbent and compare every change point with the span generator."""
    mixed, plain = inherited(True), inherited(False)
    full = plain_cap(SPAN)
    assert 0 <= full - cap(PLAIN, 2, 2, False, RATES)*SECOND < 2
    assert 1000*ceil(F(316*mixed.loaded+2*full, 1000)) == OLD_CHECK_NS
    old = F(4625) + F("2206533.442829159813891905")/100 + F(OLD_CHECK_NS, SECOND)
    old += 3*F("23.362664") + 318*(683*F(DRAW)+684*F(EXPORT))/1000
    assert old == F(menu.prefix.FEES[0])
    with redirect_stdout(None):
        # Only the extrema enter the historical fixed and retry fees.
        suffix = 2*SPAN-1
        fees = overheads({2: (LOW-suffix, HIGH-suffix, suffix)}, D("23.362664"))
    assert fees[:2] == menu.prefix.FEES[:2]
    assert prior.TARIFF[2] < RESTORE
    assert (mixed.exports, plain.exports) == (663, 684)
    assert (SPAN+PLAIN+1)//2 <= 342*PLAIN
    assert TAIL == 426319 and ceil(F(TAIL, PLAIN)) == 278
    assert LOW-316*SPAN > PLAIN
    assert MIXED % 33 == 0 and mixed.loaded > plain.loaded
    short = plain_cap((SPAN+PLAIN+1)//2)
    last = plain_cap(TAIL)
    pair = max(plain.loaded+last, 2*short)
    print("Full mixed, plain, tail, short, split, pair ns", mixed.loaded, plain.loaded,
          full, last, short, pair)
    print("Integration draw, export ms", *map(float, boundary(5)))
    # (first 316 full spans) + (one or two final spans).
    table = {}
    cases = 0
    for b in (316, 317):
        for s in menu.SHIFTS:
            h = b-2*s+1
            draws = h*662+(317-h)*683+(b-316)*278
            exports = draws+b+1
            check_ns = h*mixed.loaded+(316-h)*plain.loaded+(full if b == 316 else pair)
            exits = h-1+663+(317-h)*683+(b-316)*278
            assert 298 <= h-1 < h <= 316 and exits <= 13_959
            table[s+10*(b-316)] = draws, exports, check_ns, exits
            # The mixed prefix starts with h complete charges. Even the
            # exceptional tail split occurs entirely after those spans.
            ends = (LOW, 317*SPAN-1) if b == 316 else (
                b*SPAN, b*SPAN+1, b*SPAN+PLAIN, b*SPAN+PLAIN+1, HIGH)
            for total in ends:
                at = count = cuts = touched = 0
                prefix = total-(2*s*SPAN-1)
                parts = list(lengths(total, PLAIN))
                for size in parts:
                    width = MIXED if at < prefix else PLAIN
                    touched += int(width == MIXED)
                    intervals = (size-1)//width+1
                    count += intervals
                    if at+size <= prefix:
                        cuts += 1
                    else:
                        cuts += intervals + int(at < prefix)
                    at += size
                assert at == total and touched == h and cuts <= exits
                assert count <= draws and count+len(parts) <= exports and len(parts) <= b+1
                cases += 1
    for r in range(1, PLAIN+1):
        a, b = lengths(SPAN+r, PLAIN)
        assert a+b == SPAN+r and max(a, b) <= (SPAN+PLAIN+1)//2
        assert sum((x-1)//PLAIN+1 for x in (a, b)) <= 684
    print("Endpoint and full split tests", cases, PLAIN)
    return table


def reductions(table, reserve):
    """Integer-tick fee differences, leaving every retry and fixed fee intact."""
    draw, publish = boundary(reserve)
    result = np.zeros(20, dtype=np.int64)
    for g, (draws, exports, checks, exits) in table.items():
        delta = (318*683-draws)*draw + (318*684-exports)*publish
        delta += F(OLD_CHECK_NS-checks, 10**6)
        delta += (1-g//10)*RESTORE
        if reserve == 5:
            delta += 2*(13959-exits)
        assert delta > 0 and (delta*TICK).denominator == 1
        result[g] = int(delta*TICK)
    return result


def inventory():
    with redirect_stdout(None):
        columns, rows, cells, keys = menu.prefix.inventory()
        groups = coverage.classes(columns, rows, cells, keys)
    counts = np.bincount(groups, minlength=20)
    m, p = (int(rate*TICK) for rate in (menu.MIXED, menu.PLAIN))
    extremes = []
    for b, expected in prior.CAPACITIES.items():
        for s, size in zip(menu.SHIFTS, expected, strict=True):
            same = groups == s+10*(b-316)
            assert int(counts[s+10*(b-316)]) == size
            prices = keys[same]-(2*s*SPAN-1)*(p-m)
            assert not np.any(prices % m)
            extremes.extend([menu.blocks.ORIGIN+int(a)//m for a in (prices.min(), prices.max())])
    print("Inventory and extrema", len(keys), min(extremes), max(extremes))
    assert LOW <= min(extremes) and max(extremes) <= HIGH
    return keys, groups


def replay():
    table = check_counts()
    discount = reductions(table, 5)
    pilot = reductions(table, 1)
    keys, groups = inventory()
    anchor, before, _ = prior.prices(keys, groups, prior.RATE)
    # The shifts are exact ticks. Check underflow before subtracting.
    assert min(int(before.min()), int(keys.min()))-int(discount.max()) > -(1 << 63)
    reduced = keys-discount[groups]
    after = before-discount[groups]
    assert np.array_equal(after, prior.prices(reduced, groups, prior.RATE)[1])
    # Check that rounding the non-decimal fee cannot cause cross-class ties.
    m = int(menu.MIXED*TICK)
    assert len({int(after[np.argmax(groups == g)]) % m for g in table}) == len(table)
    plans, target = menu.grid.plans()
    assert len(plans) == 14
    best = []
    for density, original in PLANS.items():
        n, a, score = menu.grid.quota(WINDOWS, target, density)
        assert (n, a, round(score, 15)) == (original.jobs, original.grants, original.score)
        cases = plans if density == 1 else [menu.grid.depth.Plan(
            "stress", WINDOWS, n, a, score, D(0), D(0))]
        for policy in cases:
            assert policy.score >= target
            limits = coverage.deadlines(policy.jobs, original.rank)
            full = menu.charge(policy, prior.TARIFF, distinct=True)
            light = menu.charge(policy, prior.TARIFF)
            assert full-light > policy.jobs*F(int((discount-pilot).max()), TICK)
            direct, spans, _ = prior.forward(reduced, groups, limits)
            # Reverse heap-free selection with the archived decimal billing path.
            sums = coverage.ceilings(after, limits)
            rounded = anchor*policy.jobs+F(sums[1], TICK)
            assert 0 <= rounded-direct < F(policy.jobs, TICK)
            rate = D(prior.RATE.numerator)/prior.RATE.denominator
            _, reverse = coverage.budget(density, policy.jobs, policy.grants,
                                         policy.windows, sums, rate)
            extra = (D("204.122262")-coverage.SETUP)*(policy.jobs+D("1.05")*policy.grants)
            cost = (direct+full)/YEAR
            assert abs(F(reverse+extra/YEAR)-(rounded-direct)/YEAR-cost) < F(1, 10**42)
            if density == 1:
                best.append((cost, policy.windows))
            if policy.windows == WINDOWS:
                old = (prior.forward(keys, groups, limits)[0]+full)/YEAR
                lo = F(-coverage.ceilings(-discount[groups], limits)[1], TICK*YEAR)
                hi = F(coverage.ceilings(discount[groups], limits)[1], TICK*YEAR)
                assert F("18.17") < lo <= old-cost <= hi
                show = menu.bounds.audit.show
                print("Density, jobs, grants, probability, selected mixed spans",
                      density, n, a, round(score, 15), spans)
                print("Old, new, released, percent, same-list range",
                      *(show(x) for x in (old, cost, old-cost, 100*(1-cost/old), lo, hi)))
                if density == 1:
                    assert round(old, 6) == F("93512.259829")
    (winner, w), (runner, other) = sorted(best)[:2]
    assert w == WINDOWS
    print("Best two depths, gap", *(round(menu.grid.BITS(x), 6) for x in (w, other)),
          menu.bounds.audit.show(runner-winner))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    with localcontext() as context, ctx.workprec(224):
        context.prec = 60
        replay()
