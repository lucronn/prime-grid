"""Price widths jointly with a partially observed two-adic valuation histogram."""

from bisect import bisect_left
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from functools import cache
from itertools import combinations, pairwise, permutations
from math import ceil

from flint import ctx

import gfn_wave_draw as draw
from gfn_phase_transfer import HIST
from gfn_wave_draw import shared


# Common translation keeps the signed-price grid in its original coordinates.
TRANSLATION = 100_000
TAILS = tuple(sum(HIST[i:]) for i in range(1, len(HIST)))
PRIOR = (
    ((1572256, 496850, "112914.0866083554"), (1572257, 497025, "112914.1008647479")),
    ((1588130, 497025, "114037.1200260885"), (1588130, 497025, "114037.1200260885")),
)


def optimistic_cost(deficit):
    return 1000*deficit+23*max(0, deficit)+12*max(0, -deficit)


def controls():
    widths = (16, 12, 6, 3)
    histogram = (0, 0, 1, 2, 3)
    largest = histogram[1:]
    gamma = 4
    target = 5
    paired = [target-w+gamma*a for w, a in zip(widths, largest, strict=True)]
    rates = (1, 3, 4, 8)
    worst = sum(c*s for c, s in zip(paired, rates, strict=True))
    best = sorted(histogram[:4], reverse=True)
    oracle = [target-w+gamma*a for w, a in zip(widths, best, strict=True)]
    cases = mean_fail = point_fail = 0
    for indices in permutations(range(len(histogram)), 4):
        actual = [histogram[i] for i in indices]
        promoted = promote(actual, largest)
        assert sorted(promoted) == list(largest)
        assert all(a <= b for a, b in zip(actual, promoted, strict=True))
        costs = [target-w+gamma*a for w, a in zip(widths, promoted, strict=True)]
        real = [target-w+gamma*a for w, a in zip(widths, actual, strict=True)]
        for shift in range(-10, 11):
            assert sum(optimistic_cost(c+shift) for c in real) >= sum(
                optimistic_cost(c+shift) for c in oracle)
        assert sum(costs) == sum(paired)
        assert sum(c*c for c in costs) <= sum(c*c for c in paired)
        mean_fail += 5*sum(actual) > 4*sum(histogram)
        point_fail += any(c > p for c, p in zip(costs, paired, strict=True))
        for survival in permutations(rates):
            assert sum(c*s for c, s in zip(costs, survival, strict=True)) <= worst
            cases += 1
    assert mean_fail and point_fail

    # Exhaust the orders after sampling. The original fourth row is promoted.
    actual = (1, 0, 3, 0)
    promoted = promote(actual, largest)
    full = 27
    r = full-max(widths)
    original = [w-gamma*a for w, a in zip(widths, actual, strict=True)]
    enlarged = [w-gamma*a for w, a in zip(widths, promoted, strict=True)]
    assert min(original) < 0 and min(enlarged) < 0
    samples = order_checks = shortened = losses = 0
    for n in range(1, 5):
        for live in combinations(range(4), n):
            for cap in range(1, 5):
                t = min(cap, n)
                for selected in combinations(live, t):
                    def trim(credits):
                        amount = n*(target*t-sum(credits[i] for i in selected))
                        return max(0, ceil(F(amount, t*r)))

                    d = trim(original)
                    assert d <= trim(enlarged)
                    shortened += d < trim(enlarged)
                    samples += 1
                    length = min(t, max(0, cap-d))
                    orders = list(permutations(selected))
                    for order in orders:
                        spent = sum(full-original[i] for i in order[:length])
                        assert spent <= cap*(full-target)
                        order_checks += 1
                    for hits in range(1, t+1):
                        winners = set(selected[:hits])
                        first = [next(j for j, i in enumerate(order) if i in winners)
                                 for order in orders]
                        for k in range(1, cap+1):
                            lost = sum(length <= j < k for j in first)
                            assert lost*cap <= d*len(orders)
                            losses += lost
    assert shortened and losses
    print("Rearrangements, unscreened and pointwise failures", cases, mean_fail, point_fail)
    print("Unordered samples, orders, strict trim comparisons, displaced hits",
          samples, order_checks, shortened, losses)


def promote(actual, largest):
    order = sorted(range(len(actual)), key=actual.__getitem__)
    promoted = list(actual)
    for i, a in zip(order, largest, strict=True):
        promoted[i] = a
    return promoted


def joint_groups(counts, widths):
    mixed, plain = shared.RATES
    block_ms = shared.carry.L*(plain-mixed)
    gamma = ceil(block_ms/mixed)
    assert gamma == 51579 and (gamma-1)*mixed < block_ms <= gamma*mixed
    assert TAILS == (2720687, 1758989, 970861, 387918, 129763, 29759)
    assert sum(HIST) == 3600000 and counts[-1] == draw.SIZE > TAILS[0]
    boundaries = [draw.SIZE-t for t in TAILS]
    ends = sorted(set(counts) | set(boundaries))
    credits = []
    for n in ends:
        a = bisect_left(boundaries, n)
        w = widths[bisect_left(counts, n)]
        credits.append(w-gamma*a)
    assert all(a > b for a, b in pairwise(credits))
    assert credits[0] == 898489 and credits[-1] < 0
    total = sum(w*(b-a) for w, (a, b) in zip(credits, pairwise([0, *ends]), strict=True))
    assert total == 1568916956124-gamma*sum(TAILS)
    print("Block ms, gamma, tail sum, split count, credit sum, minimum",
          block_ms, gamma, sum(TAILS), len(ends), total, min(credits))
    return ends, [w+TRANSLATION for w in credits]


def oracle_groups(counts, widths, witness):
    assert D("1.38")*D("1.10616559472751")*D(".015386471596") > D(".023")
    assert -max(witness).ln()-draw.ranks.BASE+D(".008053088075") > D(".012")
    tables = {}
    for label, lost in (("promoted", 0), ("ideal", sum(HIST)-draw.SIZE)):
        tails = [max(t-lost, 0) for t in TAILS]
        ends = sorted(set([0, *tails, *counts]))
        rows = []
        for first, last in pairwise(ends):
            a = sum(last <= t for t in tails)
            w = widths[bisect_left(counts, last)]
            rows.append((last-first, w-51579*a))
        assert sum(m for m, _ in rows) == draw.SIZE
        assert sum(m*w for m, w in rows) == 1568916956124-51579*sum(tails)
        print("Oracle, valuation sum, credit mean", label, sum(tails),
              round(D(sum(m*w for m, w in rows))/draw.SIZE, 6))
        tables[label] = rows
    return tables


def ideal_credit(rows, allowed):
    def possible(x):
        return sum(m*optimistic_cost(x-w) for m, w in rows) <= allowed*1000

    low, high = min(w for _, w in rows), max(w for _, w in rows)+1
    assert possible(low) and not possible(high)
    while high-low > 1:
        mid = (low+high)//2
        if possible(mid):
            low = mid
        else:
            high = mid
    assert possible(low) and not possible(low+1)
    return low


def trim_debit(point, spread, cap, shortage):
    _, _, gap, variance = point
    v = variance+spread*(cap+1)*(draw.upper(draw.SIZE)-cap+shortage)/cap**2
    tail = v/(v+gap**2) if gap > 0 else D(1)
    ordinary = ((v+gap**2).sqrt()-gap)/(2*draw.UNIT)+tail
    diff = gap-draw.UNIT
    shifted = ((v+diff**2).sqrt()-diff)/(2*draw.UNIT)
    return min(ordinary, shifted)/cap, ordinary, shifted, v


def compare(ref, plans, inputs, original, joined, tables):
    rate, bill, groups = inputs
    pure, spread = original
    points, joint_spread = joined
    mix, plain = (x/1000 for x in shared.RATES)
    fee = bill.overhead+shared.carry.MIXED*mix+shared.carry.PLAIN*plain
    retry = bill.retry+D("1.05")*shared.carry.SPAN*plain
    premium = shared.carry.L*(plain-mix)
    original_cap = 1572256 if ref.density == 1 else 1588129

    @cache
    def raw(cap):
        return draw.score(ref.density, cap, rate)

    def price(cap, x, moved, days):
        score, retries, _ = raw(cap)
        schedule = shared.Campaign(ref.density, cap, cap, retries, score,
                                   cap*x, 3*cap, moved, bill)
        return schedule.price(*shared.RATES).total+days*shared.final.DAY

    @cache
    def score(cap, index):
        gross, _, missing = raw(cap)
        loss, _, _, _ = trim_debit(points[index], joint_spread, cap, missing)
        return gross-loss

    for p, (old_cap, old_x, years) in enumerate(plans):
        old_blocks = shared.final.wave.upper_blocks(old_cap, groups)
        assert old_blocks-3*old_cap == 3488745
        old_total = price(old_cap, old_x, old_blocks, 7)
        assert abs(old_total-D(years)) < D("1e-8")
        chosen = pure[draw.GRID.index(old_x)]
        old_gross, old_starts, missing = raw(old_cap)
        old_score = old_gross-trim_debit(chosen, spread, old_cap, missing)[0]
        target = raw(original_cap)[0] if p else ref.required
        assert target <= old_score
        for required in (target, old_score):
            offers = []
            for cap in range(old_cap-1, old_cap+17):
                if raw(cap)[0] <= required:
                    continue
                # A larger net credit always has a lower price at a fixed cap.
                # The signed variance need not change monotonically with credit.
                for j in reversed(range(len(points))):
                    if score(cap, j) >= required:
                        x = points[j][0]-TRANSLATION
                        offers.append((price(cap, x, 3*cap, 8), cap, j))
                        break
            total, cap, index = min(offers)
            x = points[index][0]-TRANSLATION
            assert 0 < index < len(points)-1
            adjacent = [score(cap, j) for j in (index-1, index, index+1)]
            neighbors = [score(c, index) for c in (cap-1, cap, cap+1)]
            assert adjacent[2] < required <= min(adjacent[:2])
            assert neighbors[0] < required <= min(neighbors[1:])
            _, starts, short = raw(cap)
            debit, one, two, variance = trim_debit(points[index], joint_spread, cap, short)
            saved = old_total-total
            direct = ((old_cap-cap)*fee+(old_starts-starts)*retry
                      +(old_blocks-3*cap)*premium+(cap*x-old_cap*old_x)*mix-86400)
            assert abs(saved-direct/shared.YEAR) < D("1e-35")
            print("Density, old cap, credit, floor, selected, target", ref.density, old_cap,
                  old_x, round(target, 16), round(old_score, 16), round(required, 16))
            print("Cap, joint credit, fixed blocks, starts, margin, variance, two trim bounds",
                  cap, x, 3*cap, starts, round(points[index][2], 7), round(variance, 3),
                  round(one, 10), round(two, 10))
            print("Debit, credit neighbors, cap neighbors", f"{debit:.12E}",
                  *(round(s, 16) for s in adjacent+neighbors))
            print("T4-years, saved, percent, speedup, more than 3",
                  round(total, 10), round(saved, 10), round(100*saved/old_total, 9),
                  round(old_total/total, 10), saved > 3)
            if required == ref.required:
                for label, rows in tables.items():
                    optimistic = []
                    for c in range(old_cap-1, old_cap+17):
                        allowance = (raw(c)[0]-required)*draw.UNIT*c
                        if allowance < 0:
                            continue
                        credit = ideal_credit(rows, allowance)
                        optimistic.append((price(c, credit, 3*c, 0), c, credit))
                    best, jobs, credit = min(optimistic)
                    print("Oracle, cap, credit, price lower, further years upper",
                          label, jobs, credit, round(best, 10), round(total-best, 10))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    with ctx.workprec(192), localcontext() as context:
        context.prec = 55
        controls()
        counts, widths, witness, bill, groups = draw.inputs()
        ends, shifted = joint_groups(counts, widths)
        original = draw.profile(counts, widths, witness)
        joint = draw.profile(ends, shifted, witness)
        tables = oracle_groups(counts, widths, witness)
        for ref, plans in zip(draw.prefix.OLD, PRIOR, strict=True):
            compare(ref, plans, (witness[-1], bill, groups), original, joint, tables)
