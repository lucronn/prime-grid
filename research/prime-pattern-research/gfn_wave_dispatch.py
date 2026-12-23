"""Overlap one host stage with one GFN attempt inside each recovery block."""

from contextlib import redirect_stdout
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from itertools import accumulate

import gfn_ring_interval_cost as cost
import gfn_warp_checks as checks
from gfn_checks import lengths
from gfn_inverse_price import PREMIUM
from gfn_prefix_recovery import ATTEMPTS, GAPS, INTERVALS, slow_limit
from gfn_retry_pool import SETUP
from gfn_wave_final import DAY, checkpoints


YEAR = checks.YEAR
SPAN = checks.SPAN
COLD = len(GAPS)*(1+(ATTEMPTS-1)*INTERVALS)
MIXED, PLAIN = (ms/1000 for ms in cost.REFERENCE[:2])


@dataclass(frozen=True)
class Start:
    rank: int
    span: int = 0
    attempt: int = 1


def block(first, stop, *, intervals=INTERVALS, attempts=ATTEMPTS):
    """Yield (run now, prepare concurrently) for one half-open range of ranks.

    Send None on completion (including quarantine) or a rejected span index
    after reserving its retry. Close on a denied ticket or verified stop.
    The caller binds each start to its own protected checkpoint.
    """
    if first < 0 or stop < first or intervals < 1 or attempts < 1:
        raise ValueError("invalid range or attempt limit")
    fresh = (Start(rank) for rank in range(first, stop))
    current = next(fresh, None)
    waiting = None
    while current is not None:
        if waiting is None:
            waiting = next(fresh, None)
        rejected = yield current, waiting
        retry = None
        if rejected is not None:
            if not current.span <= rejected < intervals:
                raise ValueError("invalid rejection index")
            previous = current.attempt if rejected == current.span else 1
            if previous >= attempts:
                raise ValueError("quarantine required")
            retry = Start(current.rank, rejected, previous+1)
        if waiting is None:
            current = retry
        else:
            current, waiting = waiting, retry


def geometry():
    """Exercise split tails and bound every non-full-mixed interval in advance."""
    carry = checks.carry
    extra = checks.stream.old.MAX_EXTRA
    lower, upper = carry.MIN_STEPS-extra, carry.HEIGHT-2
    tail_width = carry.checks.PLAIN
    assert SPAN == 1 << 20 and carry.L == 8*SPAN
    assert checks.FULL*SPAN+tail_width < lower < upper < INTERVALS*SPAN
    boundary = (INTERVALS-1)*SPAN
    assert lower < boundary < upper
    # The plain suffix is an integral number of spans minus one step.
    # Its start crosses a span boundary only at remainder SPAN-1.
    edges = (lower, boundary-2, boundary-1, boundary, boundary+1,
             boundary+tail_width, boundary+tail_width+1, upper)
    for shift in range(4, 11):
        pure = shift*carry.L-1
        assert (upper-pure+SPAN-1)//SPAN == 310-8*(shift-1)
        for total in edges:
            sizes = tuple(lengths(total, tail_width))
            ends = tuple(accumulate(sizes))
            assert ends[-1] == total and len(ends) <= INTERVALS
            assert sizes[:checks.FULL] == (SPAN,)*checks.FULL
            assert total-ends[checks.FULL-1] >= 842003
            assert total-pure <= ends[checks.FULL-1]
            slow = sum(size < SPAN or end > total-pure for size, end in zip(sizes, ends, strict=True))
            assert slow <= 8*shift+1 <= 81
    print("Phase/tail endpoint checks", len(edges)*7)


def schedules():
    with redirect_stdout(None):
        _, combined = checks.tune()
        weighted = checks.rectangular()
    original = (checks.inherited(True), checks.inherited(False))
    return {"inherited": original, "tuned": combined, "weighted": weighted}


def verify_fees(plan, original):
    """Reconstruct the actual setup and both old per-attempt envelopes."""
    carry = checks.carry
    old_mixed, old_plain = original
    assert SETUP == 4625 and PREMIUM == D("1.05")
    assert (old_mixed.width, old_plain.width) == (1584, 1537)
    assert cost.REFERENCE[2:] == (checks.warp.DRAW_MS, checks.warp.EXPORT_MS)
    with redirect_stdout(None):
        premium = carry.pool.receipts().fast/100
        terminal = carry.pool.upward(carry.seconds(carry.TERMINAL_COUNTS))
    full = 310*old_mixed.loaded+6*old_plain.loaded+checks.FULL*checks.BOUNDARY
    tail = D(checks.TAIL+checks.BOUNDARY)/checks.SECOND
    delta = plan.bill.overhead-(SETUP+premium+3*terminal+D(full)/checks.SECOND+2*tail)
    assert abs(delta) < D(checks.ROUNDING)/checks.SECOND
    repeat = (plan.bill.retry-SETUP)/PREMIUM
    assert 0 <= repeat-tail < D("1e-6")
    assert SETUP < SPAN*MIXED < SPAN*PLAIN
    # Leave the original rounding slack in every reduced retry charge.
    return D(full-checks.ROUNDING)/checks.SECOND, tail


def verifier_gain(plan, slow, baseline, label, pair):
    """Use the same valuation sum for slow primary steps and cheap pure checks."""
    former, repeat = baseline
    mixed, pure = (D(row.total)/checks.SECOND for row in pair)
    assert 0 < pure <= mixed <= repeat
    assert max(row.exports for row in pair) <= 684
    # Positive slope means the previous upper valuation event is still adverse.
    slope = checks.carry.L*(PLAIN-MIXED)-8*(mixed-pure)
    assert slope > 0 and 3*plan.jobs <= plan.high <= 9*plan.jobs
    mixed_count = 310*plan.jobs-8*plan.high
    pure_count = checks.FULL*plan.jobs-mixed_count
    direct = plan.jobs*former-mixed_count*mixed-pure_count*pure
    if label == "weighted":
        setup, fixed = checks.reserve()
        direct -= (setup*plan.jobs+fixed)/checks.SECOND
    fast = plan.retries-slow
    retries = PREMIUM*fast*(SPAN*(PLAIN-MIXED)+repeat-mixed)
    assert direct > 0 and retries > 0
    print(label, "mixed, pure, slope s, direct and retry years", mixed_count, pure_count,
          round(slope, 6), round(direct/YEAR, 9), round(retries/YEAR, 9))
    return (direct+retries)/YEAR


def gain(starts, prep, switch):
    if not 0 <= prep <= SETUP-1025 or not 0 <= switch:
        raise ValueError("invalid staging charges")
    # A canceled pending stage already owns a paid start. The formula
    # increases the remaining cost for each extra start, even above COLD.
    return D(max(0, starts-COLD)*prep-starts*switch)/YEAR


def prices():
    geometry()
    arms = schedules()
    for plan, expected in zip(cost._plans()[1], cost.EXPECTED, strict=True):
        base = plan.price(*cost.REFERENCE).total+4*DAY
        assert round(base, 6) == expected
        (retries, slow), rows = checkpoints(plan.jobs)
        assert retries == plan.retries and [k for k, _, _ in rows] == [plan.jobs-g for g in GAPS]
        assert all(81*k <= slow_limit(k) and weight >= 0 for k, weight, _ in rows)
        assert plan.score > D(".500088")
        starts = plan.jobs+retries
        fees = verify_fees(plan, arms["inherited"])
        print("Density, score, caps, starts, cold", plan.density, round(plan.score, 19),
              plan.jobs, retries, slow, starts, COLD)
        savings = {"published": D(0)}
        for label, pair in arms.items():
            savings[label] = verifier_gain(plan, slow, fees, label, pair)
        assert 0 < savings["inherited"] < savings["tuned"] < savings["weighted"]
        print("Arm, serial, then 60 s switch at 0, 1800, 3600 stageable seconds")
        for label, saving in savings.items():
            serial = base-saving
            print(label, round(serial, 9), *(round(serial-gain(starts, h, 60), 9)
                                            for h in (0, 1800, 3600)))
        print("Break-even stage s at 60 s switch", round(D(60*starts)/(starts-COLD), 9))
        for h in (1800, 3600):
            saved = gain(starts, h, 60)
            assert saved > 200
            ratio = base/(base-saved)
            print("Prep s, host years, saved years, %, ratio, additional s/start",
                  h, *(round(x, 9) for x in (D(starts*h)/YEAR, saved, 100*saved/base,
                                             ratio, saved*YEAR/starts)))
            combined = saved+savings["weighted"]
            print("With weighted checks, years saved, %, ratio, additional us/all billed steps",
                  *(round(x, 9) for x in (combined, 100*combined/base, base/(base-combined),
                        combined*YEAR*10**6/(plan.jobs*(checks.carry.HEIGHT-2)+PREMIUM*retries*SPAN))))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable schedule and price checks")
    with localcontext() as context:
        context.prec = 60
        prices()
