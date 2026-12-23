"""Stress the existing 42-bit prefixes at a single unrounded delivery target."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext

from flint import ctx

import gfn_discovery_prefix42 as prefix
from gfn_discovery_prefix42 import WINDOWS, blocks


BASE = prefix.CASES[D(1)][0]
MAXIMUM = 17*blocks.BLOCK


def sampled_limits(jobs, ranks):
    """Keep all prior full blocks and change only the last sampled rank."""
    full = (jobs-1)//blocks.BLOCK
    cutoffs = prefix.limits(full*blocks.BLOCK)
    for rank in ranks:
        if rank > cutoffs[-1][1] and 489*rank >= 1000*(jobs+blocks.MARGIN):
            cutoffs.append((jobs-full*blocks.BLOCK, rank))
            break
    used = 0
    for count, rank in cutoffs:
        used += count
        assert rank in ranks and 1 <= count <= blocks.BLOCK
        assert 489*rank >= 1000*(used+blocks.MARGIN)
    assert used == jobs and len(cutoffs) <= 17
    return cutoffs


def crossing(rate, target):
    """Find a quota with a below-target predecessor. Check the local staircase."""
    lo, hi = BASE-1, MAXIMUM
    while hi-lo > 1:
        mid = (lo+hi)//2
        if blocks.delivery(mid, rate, WINDOWS)[0] >= target:
            hi = mid
        else:
            lo = mid
    prior = blocks.delivery(lo, rate, WINDOWS)[0]
    score, grants = blocks.delivery(hi, rate, WINDOWS)
    assert prior < target <= score < blocks.delivery(hi+1, rate, WINDOWS)[0]
    print("Adjacent scores", round(prior, 15), round(score, 15))
    return hi, grants, score


def quote(keys, limits, jobs, grants, score):
    # The tariff depends on quantities, not the density label. Use the
    # nominal physical cost schedule even outside the three archived rates.
    totals = blocks.ceilings(keys, limits)
    work = tuple(blocks.amount(total, jobs) for total in totals)
    return prefix.costs(D(1), WINDOWS, jobs, grants, score, work, True)


def main():
    if not __debug__:
        raise RuntimeError("Enable prefix checks")
    with localcontext() as decimal, ctx.workprec(224):
        decimal.prec = 60
        schedules = prefix.quotas()
        ranks = sorted({rank for n, _, _ in schedules.values() for _, rank in prefix.limits(n)})
        assert len(ranks) == 22 and ranks[-1] == 3_594_948
        # Original simultaneous upper count at the weakest prefix.
        upper = prefix.upper_count(17_207)
        assert upper == 18_278 and (-D(41*upper)/(prefix.DRAWS-1)).exp() > D(".489")
        target = blocks.delivery(BASE, D(1), WINDOWS)[0]
        cap = prefix.SIZE42*12//25-blocks.MARGIN
        assert cap == 1_679_783 and prefix.limits(cap)[-1][1] == prefix.SIZE42
        print("Original rank formula cap, modeled score at .94", cap,
              round(blocks.delivery(cap, D(".94"), WINDOWS)[0], 15))
        with redirect_stdout(None):
            keys = prefix.inventory()[-1]
        for rate in (D(1), D(".99"), D(".95"), D(".94")):
            print("Rate, fixed-count score", rate, round(blocks.delivery(BASE, rate, WINDOWS)[0], 15))
            if rate in prefix.CASES:
                original = schedules[rate, WINDOWS]
                old = quote(keys, prefix.limits(original[0]), *original)
                print("Archived count, score, years", original[0], round(original[2], 15), round(old[0], 6))
            jobs, grants, score = crossing(rate, target)
            limits = sampled_limits(jobs, ranks)
            prices = quote(keys, limits, jobs, grants, score)
            print("Jobs, retry grants, last rank", jobs, grants, limits[-1][1])
            print("Years base, screen, arithmetic, combined stress", *(round(x, 6) for x in prices))


if __name__ == "__main__":
    main()
