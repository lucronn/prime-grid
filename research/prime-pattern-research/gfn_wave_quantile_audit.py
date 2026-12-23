"""Reprice the 32-way schedule from the archived 40-bit order statistics."""

from bisect import bisect_left
from contextlib import redirect_stdout
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from functools import cache
from itertools import accumulate, pairwise
from math import floor
from pathlib import Path

import gfn_prefix_recovery as incidents
from gfn_cell_budget import carry, tariff
from gfn_shift_four import ENDS
from gfn_wave_final_audit import HEIGHT, exposure, late_limits
from gfn_wave_shared_audit import mean_floors, shortage
from gfn_wave_slots import COUNTS, PREFIXES, WIDTHS, YEAR


MIXED = D("6.48008869930816857") / 1000
PLAIN = D("6.51993273160819188") / 1000
BASE = D(".61167")


def read_endpoints():
    source = Path(__file__).with_name("gfn_wave_quantile.txt")
    rows = [list(map(int, line.split())) for line in source.read_text().splitlines()]
    assert len(rows) == 8 and all(len(row) == 32 for row in rows)
    assert tuple(row[-1] for row in rows) == ENDS
    widths, counts = [], []
    last_rank = last_product = last_count = 0
    for row, bound, count in zip(rows, PREFIXES, COUNTS, strict=True):
        for j, d in enumerate(row, 1):
            # The last (32-j)/32 of this group still needs that many distinct ranks.
            suffix = ((count - last_count) * (32 - j) + 31) // 32
            rank = bound - suffix
            assert rank > last_rank and d - last_product >= rank - last_rank
            length = (16 * D(d)).ln() * (1 << 23) / D(2).ln()
            assert D("1e-35") < length - floor(length) < 1 - D("1e-35")
            widths.append(HEIGHT - 1 - floor(length))
            counts.append(count - suffix)
            last_rank, last_product = rank, d
        last_count = count
    assert tuple(counts[31::32]) == COUNTS and tuple(widths[31::32]) == WIDTHS
    assert all(x > y for x, y in pairwise(widths))
    assert D(widths[0]) / HEIGHT + (D(".10413824981602") + D(".43909591818812") *
                                  D(".002452")) / 2 < D(".06")
    return counts, widths


def interpolate(counts, rates):
    """Adjacent witnesses suffice when their excess means and sums are ordered."""
    means = [-r.ln() - BASE for r in rates]
    sums = [m * x for m, x in zip(COUNTS, means, strict=True)]
    assert min(means) >= 0 and means == sorted(means, reverse=True)
    assert sums == sorted(sums)
    result = []
    for m in counts:
        j = bisect_left(COUNTS, m)
        if m == COUNTS[j]:
            result.append(rates[j])
            continue
        excess = min(D("1.216") - BASE, sums[j] / m)
        if j:
            excess = min(excess, means[j - 1])
        result.append(D(floor((-BASE - excess).exp() * 10**10)) / 10**10)
    assert result == sorted(result) and result[31::32] == rates
    return result


@dataclass(frozen=True)
class Schedule:
    offset: D
    targets: tuple
    credits: tuple
    losses: tuple


def schedules(counts, rates, widths):
    for tick in range(-8, 9):
        offset = D(tick) / 4
        targets = tuple(floor(m * b + offset * (D(".253") * m).sqrt())
                        for m, b in zip(counts, rates, strict=True))
        assert all(a < b for a, b in pairwise(targets))
        pieces = [w * (end - start) for w, (start, end) in
                  zip(widths, pairwise((0,) + targets), strict=True)]
        losses = tuple(shortage(t, m, b) for t, m, b in
                       zip(targets, counts, rates, strict=True))
        yield Schedule(offset, targets, tuple(accumulate(pieces, initial=0)), losses)


def credit(plan, widths, k):
    j = bisect_left(plan.targets, k)
    start = plan.targets[j - 1] if j else 0
    return plan.credits[j] + widths[j] * (k - start)


def grid(cap, density, plans, counts, widths, rates):
    p = D("1.781072417990198") * 79 * density / HEIGHT
    a = p * D(".06").exp()
    attempts, slow = incidents.capacities(cap, incidents.PAIRED)
    caps = (attempts + 5000, slow)
    checkpoints = []
    for gap in reversed(incidents.GAPS):
        k = cap - gap
        assert 81 * k <= incidents.slow_limit(k)
        risk = incidents.pressure(k, incidents.PAIRED, caps, D(1))[0]
        checkpoints.append((k, 1 - risk, exposure(k), 1 / (1 - a)**k))
    assert all(0 <= y[1] <= x[1] <= 1 for x, y in pairwise(checkpoints))
    debit = (incidents.RESIDUAL + D(256) / ((1 << 55) - 1) + D("1e-19")
             + D("3.6e-8") + D("8e-9") + D("1e-5") + D("1e-8") + D("1e-30") + D("16e-9"))
    limits = [shortage(cap, m, b) for m, b in zip(counts, rates, strict=True)]
    results = []
    for plan in plans:
        split = bisect_left(plan.targets, cap)
        assert split < len(counts)
        hinges = plan.losses[:split] + tuple(limits[split:])
        lost_bits = sum((x - y) * v for (x, y), v in
                        zip(pairwise(widths), hinges[:-1], strict=True))
        lost_jobs = 1 + limits[-1] + lost_bits / (320000000 - widths[0])
        cost = a * lost_bits / HEIGHT
        score = -debit
        previous = D(0)
        for k, delivery, lift, reciprocal in checkpoints:
            tilt = (lift + D(credit(plan, widths, k)) / HEIGHT) / k
            assert 0 < tilt < D(".06")
            miss = (1 - p * tilt.exp())**k
            union = a * lost_jobs + cost
            chord = miss * (reciprocal - 1) * lost_jobs / k + reciprocal * cost
            bound = 1 - miss - min(union, chord)
            assert previous <= bound <= 1
            score += (bound - previous) * delivery
            previous = bound
        results.append((score, plan.offset, credit(plan, widths, cap), lost_jobs, lost_bits))
    return results, caps


def audit(panel, fees, groups, density, required, prior_cap, prior_bits, prior_blocks, prior_retries):
    counts, widths, rates = panel
    plans = tuple(schedules(counts, rates, widths))

    @cache
    def options(cap):
        return grid(cap, density, plans, counts, widths, rates)

    def cheapest(cap):
        return max((row for row in options(cap)[0] if row[0] >= required), key=lambda row: row[2])

    refined = len(counts) > len(COUNTS)
    left, right = prior_cap - 1, prior_cap
    if refined:
        left, right = prior_cap - 800, prior_cap + 800
        while right - left > 1:
            mid = (left + right) // 2
            if max(options(mid)[0])[0] < required:
                left = mid
            else:
                right = mid
    rejected = max(options(left)[0])[0]
    candidate, (retries, slow) = options(right)
    score, offset, bits, shortage_jobs, shortage_bits = cheapest(right)
    assert rejected < required <= score
    blocks = 3 * right + sum(min(right, n) for n in groups)
    if not refined:
        assert (bits, blocks, retries) == (prior_bits, prior_blocks, prior_retries)
        print("Reproduced coarse crossing", density, right, offset, round(score, 16))
        return

    unit = fees.overhead + carry.MIXED * MIXED + carry.PLAIN * PLAIN
    repeat = fees.retry + D("1.05") * carry.SPAN * PLAIN
    assert unit > 320000000 * MIXED and PLAIN > MIXED
    saving = ((prior_cap - right) * unit + (prior_retries - retries) * repeat
              + (bits - prior_bits) * MIXED + (prior_blocks - blocks) * carry.L * (PLAIN - MIXED)
              - 86400) / YEAR
    same = next(row for row in options(prior_cap)[0] if row[1] == offset)
    assert same[0] >= required
    direct = ((same[2] - prior_bits) * MIXED - 86400) / YEAR
    earlier = cheapest(prior_cap)
    best_direct = ((earlier[2] - prior_bits) * MIXED - 86400) / YEAR
    print("Density, cap, offset, bits, blocks, retries, slow", density, right, offset, bits,
          blocks, retries, slow)
    print("Best below, best at crossing, chosen", round(rejected, 16), round(max(candidate)[0], 16),
          round(score, 16))
    print("Missing jobs and bits", round(shortage_jobs, 12), round(shortage_bits, 6))
    print("Direct at chosen offset, further from quota, total years",
          round(direct, 10), round(saving - direct, 10), round(saving, 10))
    print("Cheapest at old quota, direct years", earlier[1], round(best_direct, 10))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    with localcontext() as context:
        context.prec = 55
        with redirect_stdout(None):
            fees = tariff(4, carry.prices())
            groups = late_limits()
            witnesses = mean_floors()
        counts, widths = read_endpoints()
        rates = interpolate(counts, witnesses)
        print("Count, first/last widths, sums of widths and scaled rates",
              len(counts), widths[0], widths[-1], sum(widths), int(sum(rates) * 10**10))
        for panel in ((COUNTS, WIDTHS, witnesses), (counts, widths, rates)):
            audit(panel, fees, groups, D(1), D(".500088250030704"),
                  1569989, 753147829030, 8197165, 3127546)
            audit(panel, fees, groups, D(".99"), D(".500088407581535"),
                  1585854, 755737647495, 8246307, 3159074)
