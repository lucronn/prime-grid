"""Exact nominal cutoff prices for a faster mixed rate, keeping K on plain spans.

evaluate_runs(*samples) takes verified, independently recounted connected trials.
Run without arguments to check the historical plan without using new timings.
All power costs use the original price order at the public 42-bit deadlines.
"""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from math import ceil, floor

from flint import ctx
import numpy as np

import gfn_family_column_forty_price as bounds
from gfn_family_column_coverage import M, P, SHIFTS, blocks, grid, prefix
from gfn_family_column_price import BATCH_SECONDS, EARLY, SCREEN_SECONDS, WINDOWS

TICK = blocks.KEY_SCALE
SPAN = 1 << 20
YEAR = 31_557_600_000
MIXED, PLAIN = map(F, blocks.RATES)
STAGED = F(blocks.K_RATES[0])*F(11_894_915_517, 12_102_613_775)
PLAIN_K = F(blocks.K_RATES[1])
TARIFF = tuple(map(F, ("201.054171", "8.930090", "11.726976", "34.324597")))
RANK = 3_418_894


def charge(plan, tariff, *, distinct=False):
    """Direct milliseconds for every line item except the initial jobs' arithmetic."""
    n = plan.jobs
    retries = F(21, 20)*plan.grants
    initial, restart, fixed = map(F, prefix.FEES)
    days = 6 + int((plan.windows << 22) > grid.depth.LOW)
    fees = 1000*(initial*n + restart*plan.grants + fixed + days*86_400)
    early = YEAR*F("58.675")*F(5350, 5300)*F(5, 4)
    late = plan.windows-EARLY
    screen = late*F(SCREEN_SECONDS)*F(25, 16) + ((late+63)//64)*F(BATCH_SECONDS)

    setup, publication, restore, redraw = tariff
    reserve = 5 if distinct else 1
    output = max(reserve, publication-F("7.853344"))
    draw = max(reserve, redraw-F("23.203218"))
    boundary = max(F("160.2131"), restore) + output + 683*(output+draw)
    fees += setup*(n+retries) + (318*n+retries)*boundary
    if distinct:
        fees += 1000*(n+retries) + 2*(13_959*n + 683*retries)
    return fees + early + 1000*screen + retries*SPAN*MIXED


def unit(mixed, plain, rate):
    """Physical milliseconds at the common origin before adding the phase key."""
    return blocks.ORIGIN*MIXED - mixed*M*(MIXED-rate) - plain*P*(PLAIN-PLAIN_K)


def compress(keys, ranks):
    """Recover s and b from the integer price key and find all class peaks.

    For total length t and suffix y=2sL-1, the old key is
    (t-origin)*m + y*(p-m) in ticks. Its residue modulo m identifies s.
    At that s, t increases with key, so the 317L split is one binary search.
    """
    assert np.all(keys[1:] >= keys[:-1])
    m, p = (int(rate*TICK) for rate in (MIXED, PLAIN))
    assert (F(m, TICK), F(p, TICK)) == (MIXED, PLAIN)
    offsets = [(2*s*SPAN-1)*(p-m) for s in SHIFTS]
    assert len({x % m for x in offsets}) == len(SHIFTS)
    residue = keys % m
    counts = {}
    peaks = [{} for _ in ranks]
    upper = np.empty_like(keys)
    base = unit(298, 1, STAGED)
    for s, offset in zip(SHIFTS, offsets, strict=True):
        rows = np.flatnonzero(residue == offset % m)
        cut = (317*SPAN-blocks.ORIGIN)*m + offset
        split = rows.searchsorted(keys.searchsorted(cut))
        assert cut-SPAN*m <= int(keys[rows[0]]) <= int(keys[rows[-1]]) < cut+SPAN*m
        counts[s] = (int(split), len(rows)-int(split), int(rows.searchsorted(ranks[-1])))
        for b, ids in ((316, rows[:split]), (317, rows[split:])):
            spans = b-2*s, 2*s-1
            for peak, end in zip(peaks, ranks, strict=True):
                count = ids.searchsorted(end)
                if count:
                    peak[spans] = F(int(keys[ids[count-1]]), TICK)
            # Only the historical distinct pass needs integer ticks. Round each
            # price up by less than one tick. New pilot prices use exact fractions.
            discount = floor(TICK*(base-unit(*spans, STAGED)))
            assert 0 <= discount < 2**63 and keys[ids[0]] > 0
            upper[ids] = keys[ids]-discount
    assert sum(a+b for a, b, _ in counts.values()) == len(keys)
    return peaks, upper, counts


def distinct_sums(upper, common, jobs):
    """Optimize rounded historical prices once, in forward deadline order.

    The largest available item can replace an unused item or swap with a
    later choice, since later prefixes contain all earlier ones. Negation
    puts the most expensive jobs first in the in-place partition.
    """
    assert int(upper.min()) > -(1 << 63)
    upper *= -1
    used = total = 0
    for count, rank in common:
        upper[used:rank].partition(count-1)
        total -= blocks.sum_keys(upper[used:used+count])
        used += count
    assert used < min(jobs) <= max(jobs) <= RANK
    upper[used:RANK].partition([n-used-1 for n in jobs])
    return {n: total-blocks.sum_keys(upper[used:n]) for n in jobs}


def pilot(peaks, rate):
    return [max((key+unit(*spans, rate), spans) for spans, key in peak.items())
            for peak in peaks]


def certify(plans, common, peaks, distinct, rate, tariff):
    """The distinct branch cannot overtake the pilot for a faster mixed rate."""
    maxima = pilot(peaks, rate)
    # At STAGED every prefix winner uses at most 299 mixed spans. As the
    # rate falls, those witnesses lose less than any distinct list. Higher
    # tariffs cannot increase max(5,x)-max(1,x) for either boundary fee.
    assert all(mixed <= 299 for _, (mixed, _) in maxima)
    shared = sum(count*value for (count, _), (value, _) in zip(common, maxima[:-1], strict=True))
    fixed = sum(count for count, _ in common)
    result = []
    gaps = []
    for plan in plans:
        n = plan.jobs
        total = shared + (n-fixed)*maxima[-1][0] + charge(plan, tariff)
        # Only the 37,368 s=9 jobs in the final prefix can have fewer than
        # 306 mixed spans. This holds for every list, even if its order changes.
        steps = (306*n-8*37_368)*M
        assert steps > 299*n*M
        old = n*unit(298, 1, STAGED) + F(distinct[n], TICK)
        ceiling = old - steps*(STAGED-rate) + charge(plan, tariff, distinct=True)
        assert total > ceiling
        gaps.append((total-ceiling)/YEAR)
        result.append((total/YEAR, plan))
    print("Minimum pilot lead over distinct upper bound, years", bounds.directed(min(gaps), floor))
    return sorted(result, key=lambda row: row[0])


def crossover(best, plans, last, tariff):
    """The common 15 blocks cancel. Solve the final peak's linear inequalities."""
    # With more jobs, the rival wins if every line of the peak is below
    # the same threshold. The first crossover as the rate falls is largest.
    crossings = []
    for other in plans:
        if other.jobs > best.jobs:
            threshold = (charge(best, tariff)-charge(other, tariff))/(other.jobs-best.jobs)
            rate = min((threshold-key-unit(m, p, 0))/(m*M) for (m, p), key in last.items())
            assert pilot([last], rate)[0][0] == threshold
            crossings.append((rate, other.windows))
    if crossings:
        return max(crossings)


def first_tie(plans, center):
    """Predict the first historical crossover from the two published prices."""
    runner, = [p for p in plans if round(grid.BITS(p.windows), 4) == D("82.6250")]
    history = bounds.history(D(1))[0][0]
    historical = history*YEAR - charge(center, TARIFF)
    extra = runner.jobs - center.jobs
    # The printed runner-up is rounded to 10^-6 T4-years. Both plans share
    # the first fifteen blocks, so this estimates the final per-job maximum.
    last = (F("93924.768985")*YEAR - charge(runner, TARIFF) - historical)/extra
    suffix = (18*SPAN-1)*(PLAIN-MIXED)
    value = (last-unit(299, 17, STAGED)-suffix)/MIXED
    error = F(YEAR, 2_000_000*extra)/MIXED
    # Subtract the fixed costs of the nine 298-span blocks and the seven
    # 299-span blocks. Only the final count is not a multiple of 100,000.
    subtotal = historical - 900_000*unit(298, 17, STAGED)
    subtotal -= (center.jobs-900_000)*unit(299, 17, STAGED) + center.jobs*suffix
    excess = subtotal/MIXED
    assert excess.denominator == 1
    length, = [t for t in range(ceil(value-error), floor(value+error)+1)
               if (excess-t*center.jobs) % 100_000 == 0]
    key = length*MIXED+suffix
    tie, windows = crossover(center, plans, {(299, 17): key}, TARIFF)
    assert 0 < tie < STAGED and windows == runner.windows
    # Every other class loses ground faster, except s=9 at b=316.
    rival = (317*SPAN-1-blocks.ORIGIN)*MIXED+suffix
    assert rival+unit(298, 17, tie) < key+unit(299, 17, tie)
    print("Historical last length, first tie at ms/step and % below staged",
          length+blocks.ORIGIN, bounds.audit.show(tie), bounds.audit.show(100*(1-tie/STAGED)))
    return key, (tie, windows)


def rate_sweep(plans, common, peaks, distinct, center):
    """Follow all changes of the optimal cutoff with other charges fixed."""
    def prices_at(rate):
        with redirect_stdout(None):
            return certify(plans, common, peaks, distinct, rate, TARIFF)

    winner = center
    previous = STAGED
    while True:
        pair = crossover(winner, plans, peaks[-1], TARIFF)
        if not pair or pair[0] <= 0:
            break
        rate, windows = pair
        assert rate < previous
        prices = prices_at(rate)
        tied = [p for cost, p in prices if cost == prices[0][0]]
        assert winner in tied and windows in {p.windows for p in tied}
        winner = max(tied, key=lambda p: p.jobs)
        print("Mixed % saved, next depth, quota", bounds.audit.show(100*(1-rate/STAGED)),
              round(grid.BITS(winner.windows), 6), winner.jobs)
        previous = rate
    assert prices_at(F(0))[0][1] == winner
    for saving in (1, 2, 5, 10, 25, 50, 90, 100):
        prices = prices_at(STAGED*F(100-saving, 100))
        cost, plan = prices[0]
        fixed, = [v for v, p in prices if p == center]
        print("Hypothetical mixed % saved, depth, years, tuning gain", saving,
              round(grid.BITS(plan.windows), 6), bounds.audit.show(cost), bounds.audit.show(fixed-cost))


def replay(rate, tariff, *, sweep=False):
    if not __debug__ or not 0 < rate <= STAGED or any(
            x < old for x, old in zip(tariff, TARIFF, strict=True)):
        raise ValueError("Require enabled checks, positive nonincreasing rate and nondecreasing fees")
    with localcontext() as context, ctx.workprec(224):
        context.prec = 60
        plans, center = bounds.menu()
        assert center.windows == WINDOWS and len(plans) == 14
        last, tie = first_tie(plans, center)
        common = prefix.limits(center.jobs)[:-1]
        assert len(common) == 15
        for plan in plans:
            limits = prefix.limits(plan.jobs)
            assert limits[:-1] == common and limits[-1][1] <= RANK
        with redirect_stdout(None):
            keys = prefix.inventory()[-1]
        assert len(keys) == prefix.SIZE42
        peaks, upper, counts = compress(keys, [rank for _, rank in common] + [RANK])
        assert [counts[s][:2] for s in SHIFTS] == [
            (1250730, 551149), (636982, 272807), (330946, 133415),
            (148295, 71361), (123364, 47220), (18669, 18777)]
        assert counts[9][2] == 37_368
        del keys
        distinct = distinct_sums(upper, common, [plan.jobs for plan in plans])
        del upper

        prior = certify(plans, common, peaks, distinct, STAGED, TARIFF)
        assert [m for _, (m, _) in pilot(peaks, STAGED)] == [298]*9 + [299]*7
        assert peaks[-1][299, 17] == last
        assert crossover(center, plans, peaks[-1], TARIFF) == tie
        historical, error = bounds.history(D(1))
        assert not error and prior[0] == (historical[0], center)
        before = center.jobs*unit(298, 1, STAGED) + F(distinct[center.jobs], TICK)
        excess = before + charge(center, TARIFF, distinct=True) - historical[1]*YEAR
        assert 0 <= excess < F(center.jobs, TICK)
        assert round(prior[1][0], 6) == F("93924.768985")
        print("Reproduced pilot, distinct", *map(bounds.audit.show, historical))
        if sweep:
            rate_sweep(plans, common, peaks, distinct, center)
        prices = certify(plans, common, peaks, distinct, rate, tariff)
        fixed, = [cost for cost, plan in prices if plan == center]
        _, _, lower, upper = bounds.bounds(D(1), rate, tariff)
        assert lower[0] <= fixed <= upper[0]
        best_cost, best = prices[0]
        assert fixed-best_cost <= max(0, -bounds.cutoff(rate, tariff, lower, upper)[0])
        print("Fixed 82.6875-bit bill, years", bounds.audit.show(fixed))
        for cost, plan in prices[:2]:
            print("Depth, windows, jobs, grants, score, T4-years", round(grid.BITS(plan.windows), 8),
                  plan.windows, plan.jobs, plan.grants, round(plan.score, 15), bounds.audit.show(cost))
        print("Winner lead, saved vs fixed depth, saved vs prior", *map(bounds.audit.show,
              (prices[1][0]-best_cost, fixed-best_cost, historical[0]-best_cost)))
        crossing = crossover(best, plans, peaks[-1], tariff)
        if crossing and crossing[0] > 0:
            threshold, windows = crossing
            assert threshold <= rate
            print("Next tie with depth, mixed ms/step, % below staged at fixed fees",
                  round(grid.BITS(windows), 8), bounds.audit.show(threshold),
                  bounds.audit.show(100*(1-threshold/STAGED)))
        return best, best_cost, fixed


def evaluate_runs(*samples):
    """Take verified five-tuples from the sustained trial verifier."""
    if not samples or not all(sample[0] is True for sample in samples):
        raise ValueError("Expected passing sustained trials")
    _, ratios, peaks, setups, fees = zip(*samples, strict=True)
    rate = max(STAGED*F(max(ratios)), F(max(peaks)))
    records = [(F(setup), *map(F, row)) for setup, row in zip(setups, fees, strict=True)]
    tariff = tuple(map(max, zip(TARIFF, *records, strict=True)))
    return replay(rate, tariff)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--sweep", action="store_true", help="trace cutoff switches at historical fees")
    parser.add_argument("--rate", type=F, default=STAGED, help="Mixed ms/step, decimal or fraction")
    parser.add_argument("--fees", type=F, nargs=4, metavar=("SETUP", "PUBLISH", "RESTORE", "REDRAW"),
                        default=TARIFF, help="Full tariffs including historical floors, milliseconds")
    args = parser.parse_args()
    replay(args.rate, tuple(args.fees), sweep=args.sweep)
