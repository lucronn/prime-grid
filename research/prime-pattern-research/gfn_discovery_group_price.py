"""Matched price and first-denial risk for shared weighted final checks."""

from contextlib import redirect_stdout
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from functools import cache

from flint import ctx

import gfn_discovery_pair_tickets as pair
import gfn_discovery_triple_price as triple
from gfn_discovery_pair_check import LIMIT, LINK, RUN
from gfn_discovery_pair_price import ALARM, RISK_EXPONENT
from gfn_rectangular_stream import COMPARE, CONVERT, PRODUCT, SECOND, SQUARE


DAY = 86400
SPANS = 318
MIXED = 298
OLD = triple.Policy(True, True)


@dataclass(frozen=True)
class Exposure:
    severity: int
    mean: D
    repeat: D
    single: D
    overload: D
    change: D


@dataclass(frozen=True)
class Result:
    jobs: int
    tickets: int
    slots: int
    earlier: int
    before: D
    score: D
    low: tuple
    high: tuple
    bounds: tuple


def laws(g, rate):
    for d in (1, 2):
        mean = pair.intensity(d, rate)
        u, q, _, _ = pair.parameters(d, rate)
        if d == 1:
            overload = (D(g)/6+D(g*(g-1))/2)*mean**3
            change = mean**2/2
        else:
            overload = (g*mean)**2/2
            change = mean
        yield Exposure(d, mean, u, q, overload+g*ALARM, change)


def crossing(g, density, exposures, b):
    base = pair.CASES[density][0]
    target = pair.original_target(density)
    blocks = pair.blocks
    grid = blocks.depth.GRID
    p = grid.PROBABILITY*density*blocks.depth.depth(pair.WINDOWS)
    debit = grid.DEBIT+D(3)/((pair.WINDOWS << 22)-1)
    groups = MIXED//g
    singles = SPANS-g*groups
    small = (-D(RISK_EXPONENT)).exp()

    def risk(jobs, law):
        u = law.repeat
        original = groups*law.overload+singles*law.single
        paid = (groups*g*g+singles)*u*law.single/(1-u)
        return original+paid+SPANS*jobs*u**pair.PAID+6*small

    def delivery(jobs):
        margin = blocks.MARGIN-(jobs-base)
        loss = blocks.loss(base)*(D(blocks.MARGIN)/margin)**3
        gross = (1-loss/jobs)*(1-(1-p)**jobs)
        return gross*(1-max(risk(jobs, law) for law in exposures)-b-small)-debit

    lo, hi = base, base+4000
    while hi-lo > 1:
        mid = (lo+hi)//2
        if delivery(mid) < target:
            lo = mid
        else:
            hi = mid
    before, score = delivery(lo), delivery(hi)
    assert before < target <= score
    return hi, before, score


def scaled_limit(mean, maximum):
    # Invert Bernstein before rounding. A single ticket can cross this cap.
    z = D(RISK_EXPONENT)
    inverse = mean+z/3+(2*mean*z+(z/3)**2).sqrt()
    return int(maximum*inverse)


def reserves(g, jobs, exposures, rate):
    groups = MIXED//g
    singles = SPANS-g*groups
    grants = 0
    while True:
        needs = []
        for law in exposures:
            labels = (SPANS*jobs+grants)*law.mean
            # One bounded charge per group divided by its maximum g-2.
            changed = groups*jobs*(g-1)*law.change/2
            marked = groups*jobs*law.overload+(singles*jobs+grants)*law.single
            extra = scaled_limit(changed, g-2)
            repairs = law.severity*pair.allowance(labels)+extra
            needs.append((law.severity, labels, changed, marked, repairs))
        slots = max(pair.allowance(row[3]) for row in needs)
        price = max(row[-1] for row in needs)+16*g*slots
        if price == grants:
            break
        assert price > grants
        grants = price
    bounds = []
    for d, labels, changed, marked, _ in needs:
        _, near, last = pair.cap_exponents(jobs, grants, d, rate, slots)
        denied = D(scaled_limit(changed, g-2)+1)/(g-2)
        bounds.append((pair.exponent(labels, pair.allowance(labels)+1),
                       pair.exponent(changed, denied),
                       pair.exponent(marked, slots+1), near, last))
    worst = tuple(map(min, zip(*bounds, strict=True)))
    assert min(worst) >= RISK_EXPONENT
    return grants, slots, worst


@cache
def earlier_pairs(slots, b):
    # For every additional pair, fund two ordinary powers. Test the denial.
    count = 0
    while pair.exponent((slots+1)*b, count+1) < RISK_EXPONENT:
        count += 1
    assert pair.exponent((slots+1)*b, count) < RISK_EXPONENT
    return count


def group_cost(g):
    old, peak = triple.max_cost()
    assert old == (2295, 42)
    top = (g*LIMIT).bit_length()-1
    return top+RUN+LINK-2, peak[1]+2*(g-3)


def credit(g, jobs, tickets, slots, earlier):
    old, _ = triple.max_cost()
    sq, mult = group_cost(g)
    one = D(old[0]*SQUARE+old[1]*PRODUCT)/SECOND
    combined = D(sq*SQUARE+mult*PRODUCT)/SECOND
    edge = 1+D(16*PRODUCT)/SECOND
    saved = jobs*(MIXED//g)*(g*one-combined-(g-1)*edge)
    assert g*one+20 < 30*g
    assert 5*(3*PRODUCT+2*CONVERT+COMPARE) < SECOND
    saved -= (30*g+1)*tickets+3*DAY+(slots+1)*pair.SECONDS
    saved += (164-82-2*earlier)*pair.ORDINARY
    return saved


def plan(g, density, rate, b, *, historical=False):
    exposures = tuple(laws(g, rate))
    n, before, score = crossing(g, density, exposures, b)
    if historical:
        assert g == 3
        assert (n, before, score) == triple.crossing(density, rate, b,
                                                    pair.original_target(density), OLD)
        tickets, slots, tests = triple.reserve(n, rate, OLD)
        earlier = triple.promote(slots, b)
        gross, charges, freed = triple.credit(n, tickets, slots, earlier)
        net = gross-charges+freed
    else:
        tickets, slots, tests = reserves(g, n, exposures, rate)
        earlier = earlier_pairs(slots, b)
        net = credit(g, n, tickets, slots, earlier)
    base, grants = pair.CASES[density][:2]
    record = next(row for row in pair.BILLS if row[0] == base)
    control = pair.tariff(density, base, grants, pair.original_target(density), D(record[4]))
    assert n >= record[2]

    def price(per_job):
        work = D(record[5])+(n-record[2])*per_job
        initial = pair.tariff(density, n, tickets, score, work)
        cost = tuple(t-net/pair.YEAR for t in initial)
        # Independently expand the main and paid marginal fees via the pair model.
        check = pair.marginal(n, tickets, n-base, tickets-grants, work-D(record[4]), slots)
        saving, stage, diagnoses, _, day = pair.adjustments(n, tickets, 41)
        old_net = saving-stage-diagnoses-2*day+76*pair.ORDINARY-(slots+1)*pair.SECONDS
        for i, (old, new) in enumerate(zip(control, cost, strict=True)):
            assert abs(old-new-check[i//2]-(net-old_net)/pair.YEAR) < D("1e-45")
        return cost

    low, high = price(pair.MINIMUM_MS), price(pair.MAXIMUM_MS)
    assert all(a <= b for a, b in zip(low, high, strict=True))
    return Result(n, tickets, slots, earlier, before, score, low, high, tests)


def long_groups():
    """Favorable nominal floor on this policy for g=13..298."""
    n0, r0 = pair.CASES[D(1)][:2]
    target = pair.original_target(D(1))
    depth = pair.blocks.depth
    p = depth.GRID.PROBABILITY*depth.depth(pair.WINDOWS)
    mean = pair.intensity(1, D(1))
    sizes = range(13, MIXED+1)
    overload = min((MIXED//g)*next(laws(g, D(1))).overload for g in sizes)
    # Grant a full list, retain the fixed debit and original group overloads.
    lo, hi = n0, n0+4000

    def relaxed(n):
        return (1-(1-p)**n)*(1-overload)-depth.GRID.DEBIT

    while hi-lo > 1:
        mid = (lo+hi)//2
        if relaxed(mid) < target:
            lo = mid
        else:
            hi = mid
    assert relaxed(lo) < target <= relaxed(hi)
    slots = pair.allowance(hi*overload)
    grants = 0
    while True:
        need = 16*13*slots+pair.allowance((SPANS*hi+grants)*mean)
        if need == grants:
            break
        grants = need
    # Charge no joint arithmetic, gate, position extras or deployment.
    # Maximize the released reserve and use the cheapest eligible powers.
    record = next(row for row in pair.BILLS if row[0] == n0)
    assert hi > record[2] and grants > r0
    work = D(record[5])+(hi-record[2])*pair.MINIMUM_MS
    initial = pair.tariff(D(1), hi, grants, target, work)[0]
    removed = MIXED*D(2295*SQUARE+42*PRODUCT)/SECOND
    edges = min((MIXED//g)*(g-1) for g in sizes)
    net = hi*(removed-edges)+82*pair.ORDINARY-390*grants-(slots+1)*pair.SECONDS
    assert removed < pair.MINIMUM_MS/1000-25_000  # More jobs increase the net charge.
    return hi, grants, slots, initial-net/pair.YEAR


def study():
    pair.seconds_bound()
    with redirect_stdout(None):
        b = pair.repeat_bound()
    panels = {}
    for density in pair.CASES:
        for rate in (D(1), pair.STRESS):
            old = plan(3, density, rate, b, historical=True)
            rows = {g: plan(g, density, rate, b) for g in range(3, 13)}
            panels[density, rate] = old, rows
    assert round(panels[1, 1][0].high[0], 6) == D("95650.160055")
    candidates = []
    for g in range(3, 13):
        margins = []
        for old, rows in panels.values():
            anchors = (old, rows[3]) if g > 3 else (old,)
            margins.extend(a-b for arm in anchors
                           for a, b in zip(arm.low, rows[g].high, strict=True))
        result = panels[1, 1][1][g]
        if min(margins) > 0:
            candidates.append((result.high[0], g))
        print("g, scans, jobs, grants, marked, earlier, upper, minimum margin",
              g, MIXED//g, result.jobs, result.tickets, result.slots, result.earlier,
              round(result.high[0], 9), round(min(margins), 9))
    worst = tuple(min(row.bounds[i] for _, rows in panels.values()
                      for row in rows.values()) for i in range(5))
    print("Minimum tail exponents", *(round(x, 6) for x in worst))
    if not candidates:
        print("Keep previous triple")
        return
    best = min(candidates)[1]
    n, grants, slots, floor = long_groups()
    print("g >= 13 nominal floor, jobs, grants, slots", round(floor, 6), n, grants, slots)
    assert floor > panels[1, 1][1][best].high[0]
    for (density, rate), (old, rows) in panels.items():
        row = rows[best]
        print("Selected g, density, incident rate, jobs, grants, marked, earlier",
              best, density, rate, row.jobs, row.tickets, row.slots, row.earlier)
        print("One fewer, target, funded", *(round(x, 18) for x in
                                            (row.before, pair.original_target(density), row.score)))
        print("Prices", *(round(x, 9) for x in row.high))
        anchors = [("Historical", old)]
        if best != 3:
            anchors.append(("Protected", rows[3]))
        for title, arm in anchors:
            saving = tuple(x-y for x, y in zip(arm.low, row.high, strict=True))
            print(title, "minimum saving, room in seconds/group",
                  round(min(saving), 9), round(min(saving)*pair.YEAR/((MIXED//best)*row.jobs), 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable charge and risk checks")
    with localcontext() as decimal, ctx.workprec(224):
        decimal.prec = 60
        study()
