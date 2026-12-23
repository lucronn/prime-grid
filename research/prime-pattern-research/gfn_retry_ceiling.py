"""Cost floor for shorter two-row GFN intervals under the archived retry rule."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from math import isqrt

from flint import ctx

import gfn_joint_exposure as joint
import gfn_warp_checks as checks
from gfn_clipped_pool import ONE as INCIDENT_MEAN
from gfn_clipped_pool import envelope
from gfn_discovery import INTERVALS, MIXED, PLAIN, cap, interval
from gfn_joint_exposure import campaign, cyclic
from gfn_progression_budget import RECOVERY
from gfn_retry_pool import RATES, SETUP, SPAN, YEAR


UNIT = checks.SQUARE + 2*checks.PRODUCT + checks.CONVERT + checks.DRAW + checks.EXPORT
CONSTANT = 10*checks.SECOND - 3*checks.SQUARE - checks.PRODUCT - UNIT
STEPS = checks.FULL*SPAN
RETRY_STEP = campaign.PREMIUM*max(cyclic.MIXED, cyclic.PLAIN)/1000


def check_floor(size):
    """Relax the common spacing to a positive real and drop cache products."""
    root = isqrt(8*checks.SQUARE*UNIT*size)
    return D(CONSTANT+root)/checks.SECOND


def controls():
    assert CONSTANT > 0 and STEPS <= campaign.carry.MIN_STEPS
    assert INTERVALS == checks.FULL+2 and checks.SPAN == SPAN
    assert campaign.BOUNDARY*checks.SECOND == checks.BOUNDARY
    rates = (interval(MIXED, True)[0], interval(PLAIN, False)[0],
             cap(PLAIN, 2, 2, False, RATES))
    prices = envelope("Current", rates, 310)
    assert prices.initial == D("18316.878550")
    assert prices.repeat == D("58.055971")
    # Check the relaxation against the actual two cached rows, including
    # unequal first widths and intervals with only one interior sample.
    count = 0
    for width in (29, 128, 1024, PLAIN, MIXED, 2241):
        for size in (width+1, 2*width, 2*width+1, SPAN//4, SPAN//2, SPAN):
            n, remainder = divmod(size-1, width)
            for mixed in (False, True):
                rows = [checks.geometric_row(width, k, remainder+1, n, mixed) for k in (0, 1)]
                squares = n-1+sum(row[1] for row in rows)
                products = 2*n-1+sum(row[2] for row in rows)
                actual = checks.geometric(width, (), squares, products, n+2)
                relaxed = D(CONSTANT+2*width*checks.SQUARE)+D(size)*UNIT/width
                assert actual.total >= relaxed >= check_floor(size)*checks.SECOND
                count += 1
    print("Geometric bounds checked", count)
    return prices


def evaluate(case, fee, prices):
    bill = case.price(cyclic.MIXED, cyclic.PLAIN)
    full = bill.total+fee
    old_checks = prices.initial+INTERVALS*campaign.BOUNDARY
    old_retry = SETUP+campaign.PREMIUM*(prices.repeat+campaign.BOUNDARY)
    assert abs(case.bill.retry-old_retry) < D("1e-35")
    assert abs(bill.retries*YEAR-case.retries*(old_retry+SPAN*RETRY_STEP)) < D("1e-35")
    print("Density, full years, initial checks per job", case.density, round(full, 6), old_checks)
    for setup in (3600, SETUP):
        gain = D(case.retries)*setup/YEAR
        print("Retry setup removed, ceiling years, percent", setup, round(gain, 6),
              round(100*gain/full, 6))

    # The archived tail rule returns one at or below the binomial mean.
    # With at least one reserved slot, a nonvacuous bound requires
    # J > M*(exp(lambda)-1). Ignore integer rounding, extra recovery pairs,
    # all retry checks and any additional failure risks.
    ratio = INCIDENT_MEAN.exp()-1
    prob = 1-(-INCIDENT_MEAN).exp()
    assert ratio > 0 and RECOVERY.PAIRED.pairs >= 1
    old = case.jobs*old_checks/YEAR+bill.retries

    def margin(limit):
        # The unrounded check floor divided by length decreases with length.
        # Round down only at this final length, after aggregating all spans.
        starts = D(case.jobs*STEPS)/limit
        price = check_floor(limit)+ratio*(SETUP+limit*RETRY_STEP)
        return starts*price/YEAR-old

    half = SPAN//2
    originals = 2*checks.FULL*case.jobs
    retries = int(originals*ratio)
    assert RECOVERY.retry_tail(originals, retries, 1, prob, True) == 1
    extra = case.jobs*(2*checks.FULL*check_floor(half)-old_checks)/YEAR
    credit = case.retries*half*RETRY_STEP/YEAR
    assert extra > credit and margin(half) > 817
    print("Half cap, added initial, fixed-count arithmetic saving, retry floor, net increase",
          half, round(extra, 6), round(credit, 6), retries+1, round(margin(half), 6))

    lo, hi = half, SPAN
    assert margin(hi) < 0
    while hi-lo > 1:
        mid = (lo+hi)//2
        if margin(mid) > 0:
            lo = mid
        else:
            hi = mid
    # One nanosecond per interval bounds the square-root truncation error.
    slack = D(case.jobs*STEPS)/(hi*YEAR*checks.SECOND)
    assert margin(lo) > 0 and margin(hi)+slack < 0
    print("Last excluded limit, fraction of original, margins at adjacent limits",
          lo, round(D(lo)/SPAN, 9), round(margin(lo), 9), round(margin(hi), 9))
    print("Ceiling for any shorter cap, years and percent",
          round(-margin(SPAN), 6), round(-100*margin(SPAN)/full, 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable cost checks")
    with localcontext() as context, ctx.workprec(192):
        context.prec = 60
        prices = controls()
        with redirect_stdout(None):
            schedules = joint.study()
        for case, fee in schedules:
            evaluate(case, fee, prices)
