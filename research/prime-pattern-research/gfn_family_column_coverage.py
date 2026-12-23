"""Charge the faster kernels on full spans by shift, retaining the sampled price order."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from itertools import combinations_with_replacement, product
from math import prod

from flint import arb, ctx
import numpy as np

from gfn_checks import SPAN, lengths
from gfn_discovery import MIXED, PLAIN
import gfn_discovery_fingerprint_optimum as grid
from gfn_discovery_joint_coverage import M, P, full
from gfn_discovery_parity_grid import N, SIZE
from gfn_discovery_parity_price import small_powers
from gfn_family_column_price import (
    BATCH_SECONDS, EARLY, ELIGIBLE, K, MARGIN, PLANS, SCREEN_SECONDS, WINDOWS, YEAR,
    blocks, direct_bills, matched, prefix,
)


SHIFTS = (1, 2, 3, 4, 5, 9)
SETUP = D("201.054171")
PEAKS = tuple(map(D, ("8.930090", "11.726976", "34.324597")))
SCALE = blocks.KEY_SCALE
YEAR_MS = blocks.rates.YEAR_MS


def staged_rate():
    return K * 11_894_915_517 / 12_102_613_775


def spans():
    """Check every exceptional split and the endpoints of normal remainder ranges."""
    assert (M, P) == (661*MIXED, 682*PLAIN)
    assert prefix.STEPS == (298*M, P) and ELIGIBLE == 298*M
    for tail in range(1, PLAIN+1):
        parts = list(lengths(SPAN+tail, PLAIN))
        assert sum(parts) == SPAN+tail and len(parts) == 2
        assert sum(full(x, PLAIN) for x in parts) >= P
    for s, b, tail in product(SHIFTS, (316, 317), (0, 1, PLAIN, PLAIN+1, SPAN-1)):
        total = b*SPAN + tail
        plain = 2*s*SPAN-1
        mixed = total-plain
        counted = [0, 0]
        at = 0
        for size in lengths(total, PLAIN):
            if at+size <= mixed:
                counted[0] += full(size, MIXED)
            elif at >= mixed:
                counted[1] += full(size, PLAIN)
            at += size
        assert at == total and counted[0] >= (b-2*s)*M and counted[1] >= (2*s-1)*P


def classes(columns, rows, cells, keys):
    """Enclose log2(C^(N-2) d² / (2H)) independently of the archived phase sums."""
    scale = 1 << 32
    log2 = arb(2).log()

    def down(x):
        return int((scale*x/log2).floor().unique_fmpz())

    # Use the full row multiplier inside C, unlike the separate odd-axis formula.
    right = np.array([down((N-2)*arb(x).log()) for x, _ in columns], dtype=np.int64)
    correction = {d: arb(d**2).log()-arb(2*prod(small_powers(d))).log()
                  for d in {r.d for r in rows}}
    assert len(correction) == 61
    left = np.array([down((N-2)*arb(r.key).log()+correction[r.d]) for r in rows], dtype=np.int64)
    assert int(left.max()) + int(right.max()) < 1 << 63
    shift = np.array([(r.d & -r.d).bit_length()-1 for r in rows], dtype=np.int64)
    assert set(shift) == set(SHIFTS)
    old_mixed, old_plain = (int(x*SCALE) for x in blocks.RATES)
    result = np.empty(len(keys), dtype=np.uint8)
    for start in range(0, len(keys), 100_000):
        portion = slice(start, start+100_000)
        i, j = np.divmod(cells[portion], SIZE)
        scaled = left[i]+right[j]
        # Two downward remainders could only change the top bin by one bit.
        assert np.all(scaled % scale < scale-1)
        total = scaled >> 32
        s = shift[i]
        plain = s*N-1
        b = total // SPAN
        assert np.all((316*SPAN+PLAIN < total) & (total < 318*SPAN))
        assert np.all((b-2*s)*M <= total-plain) and np.all((2*s-1)*P <= plain)
        expected = (total-blocks.ORIGIN)*old_mixed+plain*(old_plain-old_mixed)
        assert np.array_equal(keys[portion], expected)
        result[portion] = s+10*(b-316)
    print("Cells by s for 316, 317 spans", *(np.bincount(result)[np.array(SHIFTS)+offset].tolist()
                                            for offset in (0, 10)))
    return result


def adjust(keys, groups, mixed_rate, plain_rate, *, uniform=False):
    """One integer tick is 10^-12 ms. Round each extra saving down by <1 tick."""
    savings = np.zeros(20, dtype=np.int64)
    for s, bonus in product(SHIFTS, (0, 1)):
        b = 316 if uniform else 316+bonus
        extra_mixed = (b-2*s-298)*M
        extra_plain = (2*s-2)*P
        delta = extra_mixed*(blocks.RATES[0]-mixed_rate)+extra_plain*(blocks.RATES[1]-plain_rate)
        assert 0 <= delta*SCALE < (1 << 63)
        savings[s+10*bonus] = int(delta*SCALE)
    assert keys.min() > 0
    return keys-savings[groups]


def ceilings(values, limits):
    """Keep the most expensive feasible suffix, admitting earlier ranks in reverse."""
    kept = np.empty(0, dtype=values.dtype)
    slots = repeated = 0
    starts = [0] + [end for _, end in limits[:-1]]
    for i in reversed(range(len(limits))):
        n, end = limits[i]
        start = starts[i]
        assert 0 <= start <= end <= len(values) and end > 0 and n > 0
        repeated += int(values[:end].max()) * n
        slots += n
        merged = np.concatenate((values[start:end], kept))
        if len(merged) > slots:
            split = len(merged)-slots
            merged.partition(split)
            kept = merged[split:]
        else:
            kept = merged
    assert len(kept) == slots
    distinct = blocks.sum_keys(kept)
    assert distinct <= repeated
    return repeated, distinct


def small_cases():
    """Negative centered keys still represent positive bills when a slot is empty."""
    tests = 0
    for size in range(3, 7):
        for ends in combinations_with_replacement(range(1, size+1), 3):
            if any(j > end for j, end in enumerate(ends, 1)):
                continue
            limits = [(1, end) for end in ends]
            masks = np.arange(1 << size)[:, None] >> np.arange(size) & 1
            amount = np.zeros(len(masks), dtype=int)
            for end in ends:
                amount = np.minimum(amount+1, masks[:, :end].sum(axis=1))
            selected = (masks.cumsum(axis=1) <= amount[:, None]) & (masks == 1)
            for pattern in product((-2, 0, 1), repeat=size):
                values = np.array(pattern, dtype=np.int64)
                peak, distinct = ceilings(values, limits)
                assert peak == sum(max(pattern[:end]) for end in ends)
                assert distinct+9 == max(selected @ (values+3))
                tests += len(masks)
    print("Exhaustive dispatches", tests)


def budget(density, jobs, grants, windows, sums, rate):
    """Rebuild the two existing bills with the new centered sums, charging all fees."""
    case = blocks.depth.budget(density, jobs, grants, EARLY, prefix.FEES)
    work = tuple(blocks.amount(key, jobs) for key in sums)
    original = blocks.bill(case, work, prefix.STEPS, extra=True)
    control = matched(case, original, SETUP, PEAKS)
    initial = jobs*ELIGIBLE*(K-rate)/YEAR_MS
    late = windows-EARLY
    screen = late*SCREEN_SECONDS*MARGIN**2 + ((late+63)//64)*BATCH_SECONDS
    days = 2 + int((windows << 22) > grid.depth.LOW)
    return tuple(cost-initial+(screen+days*86400)/YEAR for cost in control)


def deadlines(jobs, rank):
    limits = prefix.limits(jobs)
    assert limits[-1][1] <= rank
    limits[-1] = (limits[-1][0], rank)
    return limits


def charge(density, values, rate):
    plan = PLANS[density]
    sums = ceilings(values, deadlines(plan.jobs, plan.rank))
    return budget(density, plan.jobs, plan.grants, WINDOWS, sums, rate)


def exposure(keys, adjusted, groups, nominal, rate):
    """Separate the two tariff ceilings from the change for any one full list."""
    plan = PLANS[D(1)]
    limits = deadlines(plan.jobs, plan.rank)
    unit = D(SCALE)*YEAR_MS
    savings = keys-adjusted
    least = -ceilings(-savings, limits)[1]
    most = ceilings(savings, limits)[1]+plan.jobs
    print("Same list saving interval, T4-years", D(least)/unit, D(most)/unit)
    # Even a free switch on every partial interval would leave the two
    # charges for retries and verification. At most two spans are omitted.
    missed = 2*SPAN + 316*max(SPAN-M, SPAN-P)
    fastest = max(blocks.RATES[0]-rate, blocks.RATES[1]-blocks.K_RATES[1])
    print("Ceiling for omitted primary steps, T4-years", plan.jobs*missed*fastest/YEAR_MS)

    # A full fallback at d=512 exceeds 64 bits at the original scale.
    # Round up at 10^-10 ms, then convert back after taking both maxima.
    affected = groups % 10 == 9
    affected[plan.rank:] = False
    count = int(affected.sum())
    assert count == 37_368
    excess = (K-rate)*M
    coarse = (adjusted+99)//100
    for group in (9, 19):
        penalty = (298+group//10)*excess
        coarse[groups == group] += int(penalty*(SCALE//100))+1
    sums = tuple(100*x for x in ceilings(coarse, limits))
    pilot, distinct = budget(D(1), plan.jobs, plan.grants, WINDOWS, sums, rate)
    extra = excess*(298*count+int((groups[:plan.rank] == 19).sum()))
    rounding = D(200*plan.jobs)/unit
    assert distinct <= nominal[1]+extra/YEAR_MS+rounding
    assert round(pilot, 9) == D("95372.225854327")
    assert round(distinct, 9) == D("93948.088167965")
    print("K fallback on d=512, pilot and distinct, maximum same-list loss",
          *(round(x, 9) for x in (pilot, distinct, extra/YEAR_MS)))
    changes = sum(groups[adjusted[:stop].argmax()] != groups[coarse[:stop].argmax()]
                  for _, stop in limits)
    print("Prefixes switching their worst group", changes)
    penalty = (blocks.RATES[1]-blocks.K_RATES[1])*16*P
    altered = adjusted.copy()
    altered[affected] += int(penalty*SCALE)+1
    costs = charge(D(1), altered, rate)
    print("No extra plain saving on d=512, pilot and distinct",
          *(round(x, 9) for x in costs))


def compare(keys, groups):
    rate = staged_rate()
    assert rate > D("3.760187323")
    plain = blocks.K_RATES[1]
    adjusted = adjust(keys, groups, rate, plain)
    assert not np.all(adjusted[1:] >= adjusted[:-1])
    menu, target = grid.plans()
    for density, plan in PLANS.items():
        n, grants, score = grid.quota(WINDOWS, target, density)
        assert (n, grants, round(score, 15)) == (plan.jobs, plan.grants, plan.score)
        limits = deadlines(n, plan.rank)
        assert ceilings(keys, limits) == (plan.repeated, plan.distinct)
        before = budget(density, n, grants, WINDOWS, (plan.repeated, plan.distinct), rate)
        case = blocks.depth.budget(density, n, grants, EARLY, prefix.FEES)
        direct = direct_bills(case, rate, SETUP, PEAKS)
        assert all(abs(x-y) < D("1e-44") for x, y in zip(before, direct, strict=True))
        revised = charge(density, adjusted, rate)
        assert all(x > y for x, y in zip(before, revised, strict=True))
        print("Density, former and new pilot/integration, saving and percent", density,
              *(round(t, 12) for t in (*before, *revised, max(before)-max(revised),
                                       100*(1-max(revised)/max(before)))))
        if density == 1:
            nominal = revised
            maxima = [int(groups[:stop][adjusted[:stop].argmax()]) for _, stop in limits]
            print("Repeated maxima, s plus 10 for b=317", maxima)
            # Independent forward selection in exact 1/(10^15 * 12102613775) ms.
            exact = (10294073580870992338935683993446554840, -10566861696401595836385578260215115200)
            unit = 1000 * 12_102_613_775
            for upper, value in zip(ceilings(adjusted, limits), exact, strict=True):
                assert 0 <= upper*unit-value < n*unit
    costs = []
    for plan in menu:
        limits = deadlines(plan.jobs, PLANS[D(1)].rank)
        total = budget(D(1), plan.jobs, plan.grants, plan.windows, ceilings(adjusted, limits), rate)
        costs.append((max(total), plan.windows))
    best, second = sorted(costs)[:2]
    assert best == (max(nominal), WINDOWS)
    print("Grid winner and runner-up, T4-years, gap", round(grid.BITS(best[1]), 7), round(grid.BITS(second[1]), 7),
          *(round(x, 12) for x in (best[0], second[0], second[0]-best[0])))
    exposure(keys, adjusted, groups, nominal, rate)

    for name, base, mixed, tail, uniform in (
        ("315 spans", rate, rate, plain, True),
        ("K only on extra spans", rate, K, plain, False),
        ("No additional gain", rate, *blocks.RATES, False),
        ("No extra plain gain", rate, rate, blocks.RATES[1], False),
        ("Weakest group", K-D(".065561318813131"), K-D(".065561318813131"), plain, False),
        ("Weakest pair", K-D(".063690813762626"), K-D(".063690813762626"), plain, False),
        ("K only throughout", K, K, plain, False),
    ):
        values = adjust(keys, groups, mixed, tail, uniform=uniform)
        costs = charge(D(1), values, base)
        print(name, "pilot and integration years", *(round(x, 9) for x in costs))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all pricing checks")
    with localcontext() as context, ctx.workprec(224):
        context.prec = 60
        spans()
        small_cases()
        with redirect_stdout(None):
            columns, rows, cells, keys = prefix.inventory()
        compare(keys, classes(columns, rows, cells, keys))
