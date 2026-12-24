"""Charge actual mixed rates while keeping the existing primary order and shortage bound."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from functools import cache
from itertools import accumulate, pairwise, product
from math import ceil
from pathlib import Path

from flint import arb, ctx

import gfn_family_four_joint as joint
import gfn_family_join_warm_price as warm

pilot, trio = warm.pilot, warm.trio
margin = pilot.height.margin
check = margin.check
decimal, annual, static = warm.decimal, warm.annual, warm.STATIC
LOW, CHANGE, HIGH = F(".90"), F(".96"), F("1.03")
SHIFT = 813
CAP = joint.CAP


def certify(rows, floors, counts, variance, low, shift):
    """Bound the packing debit on an entire interval with a convex majorant."""
    ball = joint.order.ball
    assert floors[-1]-shift > CAP and counts[-1] == 4_093_353
    weights = [arb(0)]
    for size, stop in zip(counts[:-1], floors[:-1], strict=True):
        if stop <= shift:
            weights.append(arb(0))
            continue
        slack = max(shift, stop-CAP)
        weights.append((ball(variance*size)+slack**2).sqrt()-slack)
    weights.append(arb(0))
    delta = [a-b for a, b in pairwise(weights)]
    assert all(d > 0 or d < 0 or d.is_zero() for d in delta)
    shortage = ball(variance*counts[-1]/(4*(floors[-1]-CAP)))

    def rates(x):
        return [row.price((x, static, static, static)) for row in rows]

    # Make the affine lower witnesses exact at the binding endpoint.
    anchor = rates(low)
    owners = list(accumulate(range(len(rows)), lambda i, j: i if anchor[i] >= anchor[j] else j))
    result = []
    for x in (low, HIGH):
        actual = rates(x)
        assert min(actual) > 0
        total = arb(0)
        for d, owner, peak in zip(delta, owners, accumulate(actual, max), strict=True):
            total += d*ball(actual[owner] if d < 0 else peak)
        result.append(1+shortage+total/(2*ball(actual[0])))
    print("Low factor, prepaid slots, debit bounds at endpoints", decimal(low), shift,
          *(v.str(12) for v in result))
    return max(result)


def shift_scan(rows, floors, counts, variance):
    """Check all 4,097 integer offsets at .90 using the actual running maxima."""
    ball = joint.order.ball
    prices = list(accumulate((r.price((LOW, static, static, static)) for r in rows), max))
    scale = 2*ball(prices[0])
    base = 1+ball(variance*counts[-1]/(4*(floors[-1]-CAP)))
    terms = [(ball(variance*size), stop, ball(q-p)/scale)
             for size, stop, (p, q) in zip(counts[:-1], floors[:-1], pairwise(prices), strict=True)
             if p < q and stop]
    first = None
    for d in range(4097):
        bound = base
        for var, stop, delta in terms:
            if stop > d:
                slack = max(d, stop-CAP)
                bound += ((var+slack**2).sqrt()-slack)*delta
        if bound < 10:
            if first is None:
                first = d
        else:
            assert bound > 10 and first is None
        if d in (SHIFT-1, SHIFT):
            print("Offset and direct .90 debit", d, bound.str(12))
    assert first == SHIFT
    print("Offsets checked and first passing at low endpoint", 4097, first)


def small():
    """Exhaustively compare real packing with prepaid bounds on small dependent stocks."""
    cases = reduced = 0
    prices = (7, 8, 11, 12, 18, 19)
    stocks = list(product((0, 1), repeat=len(prices)))
    for a, b in product(stocks, repeat=2):
        # Two equally probable scenarios with arbitrary dependence between entries.
        prefixes = tuple(zip(accumulate(a), accumulate(b), strict=True))
        floors = [(u+v)//2 for u,v in prefixes]
        for n in range(1, floors[-1]):
            for d in range(min(floors[-1]-n, 2)+1):
                cases += 1
                costs = n*prices[0]
                debit = F(1)+F((sum(a)-sum(b))**2, 16*(floors[-1]-n))
                for (u, v), f, (p, q) in zip(prefixes[:-1], floors[:-1], pairwise(prices), strict=True):
                    t = min(n, max(0, f-d))
                    costs += (n-t)*(q-p)
                    if t:
                        variance = F((u-v)**2, 4)
                        slack = f-t
                        # Exact check of twice the expected positive shortage.
                        shortage = max(0, t-u)+max(0, t-v)
                        assert (shortage+slack)**2 <= variance+slack**2
                        debit += F((q-p)*shortage, 2*prices[0])
                loss = 0
                for scenario in (a, b):
                    charges = list(accumulate(p for p, present in zip(prices, scenario) if present))
                    used = min(n, sum(amount <= costs for amount in charges))
                    loss += n-used
                    reduced += used < min(n, sum(scenario))
                assert F(loss, 2) <= debit
    assert reduced > 0
    print("Finite quota cases, individual paths cut by budget", cases, reduced)


def prepare(paths):
    """Keep the physical ordering. Reconstruct shifted prices separately in Decimal."""
    with redirect_stdout(None):
        classes, samples, hazard, variance, _ = joint.order.prepare(paths)
        budget, original, slopes = margin.costs(classes, samples, hazard, variance)
        inventory, hits, exposure, _, ranked = joint.independent.inventory(paths)
        batches, loss = check.audit.packing(ranked, inventory, hits, exposure,
                                            check.audit.variance_rate(), True)
    floors = budget.floors
    assert loss == budget.loss == 10 and len(floors) == len(batches) == 337
    assert floors == list(accumulate(size for _, size in batches))
    assert [k for _, k in ranked] == [k for _, k, _ in original]
    rows = joint.classes_at_price(original, slopes)
    counts = list(accumulate(size for _, _, size in original))
    assert pilot.MIXED*HIGH <= static*pilot.RAW
    shift_scan(rows, floors, counts, variance)
    assert certify(rows, floors, counts, variance, LOW, 0) > 10
    assert certify(rows, floors, counts, variance, LOW, SHIFT-1) > 10
    assert certify(rows, floors, counts, variance, LOW, SHIFT) < 10
    assert certify(rows, floors, counts, variance, CHANGE, 0) < 10

    baseline = {key: cost for cost, key in check.ranked_classes(inventory, decimal(static))}
    references = []
    for (_, key), (_, count) in zip(ranked, batches, strict=True):
        mixed = check.audit.price(key, 1, 1)-check.audit.price(key, 0, 1)
        references.append((baseline[key], mixed, count))
    return rows, floors, references


def tariffs(rows, floors, references, shift):
    """Integrate the active affine lines over the required number of paid slots."""
    slopes = [r.mixed for r in rows]
    intercepts = [r.price((0, static, static, static)) for r in rows]
    stops = [max(0, f-shift) for f in floors]
    staircase = pilot.height.heights.staircase

    @cache
    def lines(factor):
        values = [m*factor+c for m, c in zip(slopes, intercepts, strict=True)]
        owners = list(accumulate(range(len(rows)), lambda i, j: i if values[i]>=values[j] else j))
        return (staircase(stops, [slopes[i] for i in owners]),
                staircase(stops, [intercepts[i] for i in owners]))

    @cache
    def direct(factor):
        # Independently debit slots from the first batches until the reserve is full.
        left = shift
        pieces = []
        peak = D(0)
        for base, mixed, size in references:
            peak = max(peak, base+mixed*decimal(factor-static))
            used = min(size, left)
            pieces.append((peak, size-used))
            left -= used
        assert left == 0
        return check.prefix_price(pieces, cap=CAP)

    def seconds(factor, jobs):
        m, c = lines(factor)
        seconds = ceil((m(jobs)*factor+c(jobs))/1000)
        assert seconds == direct(factor)(jobs)
        return seconds

    return lines, seconds

def charges(plans, screen, setup, interval):
    menu = []
    for p in plans:
        assert 0 < p.jobs <= CAP and p.grants == check.retry_count(p.jobs)
        retry = F("1.05")*p.grants
        extra = (p.jobs+retry)*setup+(318*p.jobs+retry)*interval
        late = sum(screen.charges(p.windows))
        fixed = p.other+p.retry*static+late+extra
        # Remove the primary funding term entirely in the independent bill.
        other = check.quote(p.windows, D(0), decimal(static), lambda _: 0)(p.jobs)
        assert abs(decimal(fixed)-other-decimal(late+extra)) < D("1e-25")
        menu.append((fixed, p))
    return menu


def bill(menu, tariff, factor):
    _, seconds = tariff
    return min((fixed+1000*seconds(factor, plan.jobs), plan.tick, plan.jobs) for fixed, plan in menu)


def boundary(menu, tariff, target, low):
    """Use supporting lines for the whole-second bound. Check both neighboring rates."""
    lines, _ = tariff
    room = [((target-fixed)//1000*1000, p) for fixed, p in menu]
    rate = HIGH
    for _ in range(len(room)):
        m, c = lines(rate)
        limit, tick = max(((available-c(p.jobs))/m(p.jobs), p.tick) for available, p in room)
        if limit == rate:
            epsilon = F(1, 10**14)
            assert low < rate-epsilon and rate+epsilon < HIGH
            assert bill(menu, tariff, rate-epsilon)[0] <= target
            assert bill(menu, tariff, rate+epsilon)[0] > target
            # At the exact crossing the critical primary sum is a whole second.
            # Inspect the rational price here to avoid a Decimal rounding tie.
            available, plan = next(row for row in room if row[1].tick == tick)
            assert m(plan.jobs)*rate+c(plan.jobs) == available
            return rate, tick
        assert low < limit < rate
        rate = limit
    raise ArithmeticError("Active pricing lines failed to stabilize")


def compare(menu, curves, control, factors):
    for saved in (0, 1, 5):
        target = control*F(100-saved, 100)
        normal = bill(menu, curves[0], CHANGE)[0] <= target
        shift, low = (0, CHANGE) if normal else (SHIFT, LOW)
        rate, tick = boundary(menu, curves[shift], target, low)
        assert normal or rate < CHANGE
        print("Required saving, slots, best depth, maximum premium %, ms",
              saved, shift, tick/16, round(decimal(100*(rate-1)), 9),
              round(decimal(rate*pilot.MIXED), 9))
    for name, factor in {"static": static, "ninety": LOW, **factors}.items():
        if factor > HIGH:
            print(name, "above certified range")
            continue
        rate = max(LOW, factor)
        shift = SHIFT if rate < CHANGE else 0
        amount, tick, jobs = bill(menu, curves[shift], rate)
        extra = amount-bill(menu, curves[0], rate)[0]
        assert extra >= 0
        print(name, "shift, bits, jobs, years, saved vs terminal, saving %, speedup, reserve years",
              shift, tick/16, jobs, annual(amount), annual(control-amount),
              round(decimal(100*(1-amount/control)), 7), round(decimal(control/amount), 9),
              annual(extra))


def run(paths, trial):
    if trial:
        factors, setup, interval = warm.clocks(trial.read_text())
    else:
        factors, setup, interval = {}, F("98.298656"), F(0)
        print("Design thresholds using prior setup and zero additional interval fee")
    small()
    stock = prepare(paths)
    with redirect_stdout(None):
        screens = trio.checked_screens(warm.SCREEN)
        control = pilot.height.control_prices()[2]
    assert round(annual(control), 6) == D("93289.870675")
    for density, plans, scores, _ in pilot.roots.plans_for(paths):
        assert len(plans) == len(scores) == 49
        assert all(a < pilot.height.TARGET <= b for a, b in scores.values())
        for policy, (screen, _) in screens.items():
            print("Yield and screen", density, policy)
            curves = {shift: tariffs(*stock, shift) for shift in (0, SHIFT)}
            menu = charges(plans, screen, setup, interval)
            for _, p in menu:
                assert curves[0][1](static, p.jobs) == ceil((p.steps*static+p.correction)/1000)
            compare(menu, curves, control, factors)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all pricing and eligibility checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("paths", type=Path, nargs=3, help="40-bit inventory and both rank streams")
    cli.add_argument("--trial", type=Path, help="verified warm trial, omit to use prior setup only")
    args = cli.parse_args()
    with ctx.workprec(224), localcontext(prec=70):
        run(args.paths, args.trial)
