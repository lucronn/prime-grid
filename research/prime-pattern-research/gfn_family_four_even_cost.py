"""Reprice the even-enabled fourth-power family after charging every plain suffix."""
from dataclasses import replace
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from math import ceil

from flint import ctx

import gfn_family_four_even as even
import gfn_family_four_twist_cost as twist
import gfn_family_square_cost as square

# Larger of four CPU panel ratios, and largest CPU ratio aggregated by bit length.
HOST = F("1.1120471")
WIDTH = F("1.1465964")
WALL = F("1.1167932")
SIGN_HITS = (19_208, 19_138)
PREMIUM = twist.SPACING


def retry_fees(fees, plain_multiplier):
    """Reserve the more expensive raw step rate for every recovery span."""
    initial, retry, fixed = fees
    rate = max(square.menu.MIXED, square.menu.PLAIN*plain_multiplier)
    extra = square.PREMIUM*square.SPAN*(rate-square.menu.MIXED)/1000
    return initial, F(retry)+extra, fixed


def check_spans(classes, low, high):
    """Check all short tail splits, transition exits and the extreme lengths."""
    span = square.SPAN
    valuations = sorted({s for b, s, upper, count in classes})
    assert valuations == [2, 6, 10, 14, 18, 22, 26]
    assert 316*span+square.PLAIN < low < 317*span < high < 318*span
    phases = {}
    for s in valuations:
        suffix = s*twist.N-1
        phases[s] = (low-suffix, high-suffix, suffix)
        for n in (low, *range(317*span-1, 317*span+square.PLAIN+2), high):
            b = n//span
            cut = n-suffix
            position = exits = mixed = plain = 0
            for size in square.lengths(n, square.PLAIN):
                if position+size <= cut:
                    mixed += square.full(size, square.MIXED)
                    exits += 1
                elif position >= cut:
                    plain += square.full(size, square.PLAIN)
                    exits += (size-1)//square.PLAIN+1
                else:
                    exits += (size-1)//square.MIXED+2
                position += size
            assert position == n and mixed >= (b-2*s)*square.M
            assert plain >= (2*s-1)*square.P and exits <= square.exit_cap(b, s)
    print("Exits at b=316", [square.exit_cap(316, s) for s in valuations])
    return phases


def priced_groups(classes, plain_multiplier):
    groups = square.coefficients(classes)
    charged = []
    for (b, s, top, count), (base, accelerated, size) in zip(classes, groups, strict=True):
        assert size == count
        suffix = s*twist.N-1
        covered = (2*s-1)*square.P
        plain = covered*square.menu.PLAIN_K+(suffix-covered)*square.menu.PLAIN
        assert base == (top-accelerated-suffix)*square.menu.MIXED+plain+2*max(
            0, square.exit_cap(b,s)-13_959)
        charged.append((base+plain*(plain_multiplier-1), accelerated, size))
    return charged


def rerank(points, groups, factor):
    """The relative rank of high-valuation classes changes with the mixed rate."""
    rows = []
    for point in points:
        base, steps = square.most_expensive(groups, point.plan.jobs, square.RATE*factor)
        rows.append(replace(point, remaining=base/twist.YEAR,
                            accelerated=steps*square.RATE/twist.YEAR))
    return rows


def report(label, menu, groups, reference, screen, factor):
    best = min(menu, key=lambda row: row.total(screen, factor))
    cost = best.total(screen, factor)
    assert cost == twist.direct(best, groups, screen, factor)
    plan = best.plan
    print(label, "depth windows jobs grants T4-years saved % speedup",
          round(best.bits, 5), plan.windows, plan.jobs, plan.grants,
          *(round(float(x), 9) for x in (cost, 100*(1-cost/reference), reference/cost)))
    return best


def menus(density, shortage, groups, fees):
    choices = []
    for tick in range(82*16, 85*16+1):
        numerator = 1 << (tick-46*16)
        w = ceil(D(numerator)**(D(1)/16))
        assert (w-1)**16 < numerator <= w**16
        point = twist.price(w, density, shortage, groups, fees)
        if point is not None:
            choices.append(point)
    print("Yield, available ticks", density, len(choices))
    return choices


def campaign():
    live = even.screen()
    classes, low, high, fixtures = even.census(live)
    rate = even.twist.variance(max_twos=2*even.CAP)
    shortage = D(max(even.twist.stock(h, len(live), rate) for h in SIGN_HITS))
    assert shortage == 125
    del live
    terminal = twist.proof_checks(fixtures, even=True)
    phases = check_spans(classes, low, high)
    fees = square.overheads(phases, terminal)
    groups = priced_groups(classes, F(1))
    nominal = F(square.CONTROLS[D(1)])
    for density, base in square.CONTROLS.items():
        reference = F(base)
        ordinary = menus(density, shortage, groups, fees)
        stressed = rerank(ordinary, groups, PREMIUM)
        for name, menu, factor in (("Standard", ordinary, F(1)), ("Spacing", stressed, PREMIUM)):
            best = report(name+" host", menu, groups, reference, HOST, factor)
            if density == D(".99"):
                print("If only this family loses 1%, savings", float(nominal-best.total(HOST, factor)))
            if density != 1:
                continue
            for label, screen in (("equal", F(1)), ("wall", WALL), ("width", WIDTH)):
                report(name+" "+label, menu, groups, reference, screen, factor)
            twist.show(name+" audit", best, groups, reference, HOST, factor)
            tie, depth = max(((nominal-r.total(0, factor))/r.late, r.bits) for r in menu)
            print("Best late factor to tie, depth", float(tie), round(depth,5))
        if density == 1:
            more = priced_groups(classes, PREMIUM)
            both = menus(density, shortage, more, retry_fees(fees, PREMIUM))
            report("Spacing on both phases", rerank(both, more, PREMIUM),
                   more, nominal, HOST, PREMIUM)
            window = next(p for p in stressed if p.plan.windows == square.WINDOWS)
            print("Common windows host and spacing, jobs, years", window.plan.jobs,
                  float(window.total(HOST, PREMIUM)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all checks")
    with ctx.workprec(224), localcontext() as context:
        context.prec = 60
        campaign()
