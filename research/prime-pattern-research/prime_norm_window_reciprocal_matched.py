"""Compare mean full-square M4 wall times on the 58- and 10-tap reciprocal panels."""

from argparse import ArgumentParser
from decimal import Decimal as D, InvalidOperation
from math import ceil, prod

import prime_norm_window_reciprocal_phase as phase
import prime_norm_window_reciprocal_ten as ten
from prime_norm_window_queueprice import PLANS, direct, releases


DAY = direct.DAY
MS = direct.TICKS // 1000
SQUARES = direct.HEIGHT - 2
FLOOR = 2_200_000 * direct.TICKS
GOAL = D(".5")
REFERENCE = D("13.3798448")
EXAMPLES = ((D(100), D(95)), (D(100), D(90)), (REFERENCE, REFERENCE))


def ten_schedule(stages):
    """Rebuild the joint lower ratios and the measured 300 ns premium calendar."""
    shared = ten.shared_drops(ten.buckets(), ten.BITS)
    assert D(shared[68])/ten.UNIT < D(".01156")
    loss = D(".01156")+D(2**ten.BITS)/ten.H/D(".03597370")
    times, ratios = [], []
    for stage in stages:
        count = D(stage.cutoff)/stage.log_b*(1+D("1.5")/stage.log_b)
        times.append(stage.ticks+DAY+ceil(3000*count))
        q = direct.ratio(stages[-1].log_b, stage)
        common = D(shared[stage.cutoff.bit_length()-1])/ten.UNIT
        ratios.append(q*(1-loss)/(1-q*common))
    assert all(x < y for x, y in zip(times, times[1:]))
    assert all(D(".61") < x <= y < 1 for x, y in zip(ratios, ratios[1:]))
    return times, ratios


def launches(schedule, end, step, cap):
    """Assign the latest slots to the deepest list guaranteed at each start."""
    times, ratios = schedule
    counts = [max(0, min(cap, (end-time)//step)) for time in times]
    assert 0 <= counts[-1] <= counts[0] <= cap
    active = [(ratio, x-y) for ratio, x, y in zip(ratios, counts, counts[1:]) if x > y]
    return counts[0], counts[-1], active


def ten_score(slots, p):
    sigma, final_sigma = ten.SIGMA/4, ten.FINAL_SIGMA/4
    deviation = (sigma+final_sigma)/ten.LOW
    bias = (D(2)/2**38+deviation*sigma)/ten.LOW + D(".015")*deviation
    total, late, active = slots
    early = total-late
    miss = prod(((1-p*q)**n for q, n in active), start=D(1))
    errors = miss*(1+p*early*bias/(1-p))+(p*early*deviation)**2/2
    shortage = p*ten.S*final_sigma**2/(4*(ten.LOW-D(total)/ten.S))
    return 1-(1-p)**late*errors-shortage-D(".002002")-D(total+1)/2**128


def ten_price(schedule, step, reserve, deadline, base_rate, relative):
    """Price the schedule with its original final-publication requirement."""
    times, _ = schedule

    def slots(day, cap):
        return launches(schedule, day*DAY-reserve, step, cap)

    first = ten.upward(times[-1]+reserve, DAY)
    if deadline < first:
        print("  10-tap publication plus replay exceeds the 58-tap deadline")
    else:
        # For T slots and p <= min(.9, 1.3/T), the main score derivative
        # is >= .61*T*(1-p)^(T-1) > .095*T. Penalties cost < .067*T.
        target = slots(deadline, direct.CAP)
        if target[0]:
            lo, hi = D(0), min(D(".9"), D("1.3")/target[0])
            assert ten_score(target, hi) >= GOAL
            while hi-lo > base_rate*D("1e-8"):
                mid = (lo+hi)/2
                if ten_score(target, mid) >= GOAL:
                    hi = mid
                else:
                    lo = mid
            threshold = hi/base_rate
            margin = "allowable yield loss" if threshold <= 1 else "required yield gain"
            print(f"  break-even relative prime rate {threshold:.8f}, "
                  f"{margin} {abs(1-threshold):.5%}")
        else:
            print("  no 10-tap test fits the 58-tap deadline")

    if relative*base_rate*direct.CAP < GOAL:
        return None
    # For exceptional high rates, a smaller fixed launch budget suffices.
    # A lower rate of .9 already clears the target on one early slot.
    p = min(D(".9"), base_rate*relative)
    cap = min(direct.CAP, ceil(D("1.3")/p))
    lo = first-1
    hi = ten.upward(times[-1]+reserve+cap*step, DAY)
    if ten_score(slots(hi, cap), p) < GOAL:
        return None
    while lo+1 < hi:
        mid = (lo+hi)//2
        if ten_score(slots(mid, cap), p) >= GOAL:
            hi = mid
        else:
            lo = mid
    final = slots(hi, cap)
    assert ten_score(final, p) >= GOAL and (lo < first or ten_score(slots(lo, cap), p) < GOAL)
    print(f"  10 taps {hi:,} days, {hi/365.25:,.2f} years, {final[0]:,} tests")
    return hi


def compare(stages, schedule, wide, short, relative):
    replay = ceil(max(wide, short)*MS*20/18)
    base_rate = direct.GAMMA_EXP*stages[-1].log_b/(direct.HEIGHT*direct.LN2)
    print(f"58/10 taps {wide}/{short} ms, common replay {replay/MS:.7f} ms, "
          f"10-tap relative prime rate {relative}")
    for linear in (0, 1):
        def primary(price, bits):
            return max(FLOOR, SQUARES*ceil(price*MS)+direct.TICKS+2*bits*linear*MS)

        reserve = 75*DAY+SQUARES*replay+direct.TICKS
        print(f"  linear {linear} ms, 58 taps", end=" ")
        baseline = phase.crossing(stages, primary(wide, 2078), reserve+3*2078*linear*MS)
        trial = ten_price(schedule, primary(short, 360), reserve+3*360*linear*MS,
                          baseline, base_rate, relative)
        if wide == short == REFERENCE and relative == 1:
            assert baseline == (99_897_176, 99_897_269)[linear]
            assert trial == (100_419_738, 100_419_754)[linear]
        if trial is None:
            print(f"  10-tap .50 unattainable under the bound at {direct.CAP:,} attempts")
        else:
            print(f"  time saved {1-trial/baseline:.5%}, speed ratio {baseline/trial:.6f}")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("prices", nargs="*", metavar="MS", help="58-tap then 10-tap ms per square")
    parser.add_argument("--ten-rate", default="1", help="10-tap prime rate divided by reference rate")
    args = parser.parse_args()
    try:
        prices = tuple(map(D, args.prices))
        relative = D(args.ten_rate)
    except InvalidOperation:
        parser.error("prices and rate must be decimal numbers")
    if len(prices) not in (0, 2) or any(not x.is_finite() or x <= 0 for x in prices):
        parser.error("supply two positive finite prices, or omit both for illustrations")
    if not relative.is_finite() or relative < 0:
        parser.error("--ten-rate must be finite and nonnegative")
    if not __debug__:
        raise RuntimeError("Pricing requires assertions")
    stages = releases(PLANS[0], 8, direct.LAST)
    assert len(stages) == 2219 and stages[-1].cutoff == 1448*2**57
    schedule = ten_schedule(stages)
    if not prices:
        print("Illustrative prices")
    for case in ([prices] if prices else EXAMPLES):
        compare(stages, schedule, *case, relative)
