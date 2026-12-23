"""Price the ten-limb panel when the proof can finish between sieve releases."""

from bisect import bisect_right
from decimal import Decimal as D
from math import ceil
from random import Random

from prime_norm_window_reciprocal_matched import (
    DAY, FLOOR, GOAL, MS, PLANS, SQUARES, direct, launches, releases, ten_schedule, ten_score,
)


TICKS = direct.TICKS
CAP = direct.CAP
RESERVE = 75*DAY + 148_664_943*SQUARES + TICKS
HISTORICAL = 50_348_054
QUARTIC = int(137_362*365.25)
PAUSE = CAP*TICKS


def miniature():
    rng = Random(189367)
    partial = 0
    for _ in range(512):
        size = rng.randint(2, 10)
        cap = rng.randint(1, 30)
        step = rng.randint(2, 15)
        times = sorted(rng.sample(range(1, 120), size))
        rates = [D(j+1)/size for j in range(size)]
        padded = [t+cap for t in times]
        end = rng.randint(1, 250)
        total, late, active = launches((padded, rates), end, step, cap)
        starts = [end-k*step for k in range(cap, 0, -1) if end-k*step >= padded[0]]
        explicit = [sum(t <= start for t in padded)-1 for start in starts]
        assert len(starts) == total
        assert [rates[i] for i in explicit] == [q for q, n in active for _ in range(n)]+[D(1)]*late
        # One second of CPU preemption at every start, including skipped attempts.
        for consumed, (start, j) in enumerate(zip(starts, explicit, strict=True)):
            assert start-consumed >= times[j]
        partial += total > 0 and late == 0
    assert partial > 0
    print("explicit launch checks, active with no final launches", 512, partial)


def score(schedule, p, day, price):
    step = SQUARES*price+TICKS
    slots = launches(schedule, day*DAY-RESERVE, step, CAP)
    return ten_score(slots, p), slots[0], slots[1]


def crossing(schedule, p, price, *, old=False):
    times = schedule[0]
    step = SQUARES*price+TICKS
    lo = ((times[-1 if old else 0]+RESERVE)-1)//DAY
    hi = (times[-1]+RESERVE+CAP*step+DAY-1)//DAY
    assert not old or step >= FLOOR
    assert score(schedule, p, hi, price)[0] >= GOAL
    while lo+1 < hi:
        mid = (lo+hi)//2
        if score(schedule, p, mid, price)[0] >= GOAL:
            hi = mid
        else:
            lo = mid
    after, total, final = score(schedule, p, hi, price)
    assert after >= GOAL
    if not old or lo*DAY >= times[-1]+RESERVE:
        assert score(schedule, p, lo, price)[0] < GOAL
    last = bisect_right(times, hi*DAY-RESERVE-step)
    assert last > 0 and (last == len(times)) == (final > 0)
    return hi, total, final, last


def threshold(schedule, p, deadline):
    lo, hi = 1, 15*MS
    assert score(schedule, p, deadline, lo)[0] >= GOAL
    assert score(schedule, p, deadline, hi)[0] < GOAL
    while lo+1 < hi:
        mid = (lo+hi)//2
        if score(schedule, p, deadline, mid)[0] >= GOAL:
            lo = mid
        else:
            hi = mid
    good, total, final = score(schedule, p, deadline, lo)
    bad = score(schedule, p, deadline, hi)[0]
    assert good >= GOAL > bad
    print("deadline, square ticks, total, final, scores", deadline, lo, total,
          final, f"{good:.16f}", f"{bad:.16f}")
    return lo


def earlier_endpoints(stages, floor_ticks):
    """Test whether merely pricing a shallower final sieve recovers the gain."""
    first = next(i+1 for i, stage in enumerate(stages) if stage.cutoff == 2**67)
    for length in (first, 2192):
        endpoint = stages[length-1]
        p = direct.GAMMA_EXP*endpoint.log_b/(direct.HEIGHT*direct.LN2)
        schedule = ten_schedule(stages[:length])
        for price in (66_899_224, floor_ticks):
            day, total, late, _ = crossing(schedule, p, price, old=True)
            print("shortened endpoint, square ticks, days, total, final",
                  length, price, day, total, late)
        if length == first:
            times, rates = schedule
            padded = [t+PAUSE for t in times], rates
            price = ceil(1_675_456_572/32)
            print("TF67 with new spacing", crossing(padded, p, price))


def main():
    miniature()
    stages = releases(PLANS[0], 8, direct.LAST)
    nominal = ten_schedule(stages)
    times, rates = nominal
    padded = [t+PAUSE for t in times], rates
    p = direct.GAMMA_EXP*stages[-1].log_b/(direct.HEIGHT*direct.LN2)
    assert len(stages) == 2219 and stages[-1].cutoff == 1448*2**57
    assert crossing(nominal, p, 133_798_448, old=True)[0] == 100_419_738
    assert all(q >= D(".61") for q in rates)
    assert D(".61")*(1-p)**CAP > D(".26")
    historical_price = threshold(padded, p, HISTORICAL)
    assert historical_price == 66_206_770  # independent calendar
    threshold(padded, p, QUARTIC)
    threshold(padded, p*D(".95"), QUARTIC)
    floor_ticks = (FLOOR-TICKS+SQUARES-1)//SQUARES
    print("step floor in ticks, nominal publication + reserve days",
          floor_ticks, (times[-1]+RESERVE)/DAY)
    # Divide the existing logical byte models by 320 GB/s in 0.1 ns ticks.
    prices = (133_798_448, 66_899_224, 60_000_000, 55_000_000, 50_000_000,
              ceil(2_140_014_868/32), ceil(1_675_456_572/32))
    old_days = {}
    for price in prices:
        old_price = max(price, floor_ticks)
        if old_price not in old_days:
            old_days[old_price] = crossing(nominal, p, old_price, old=True)[0]
        baseline = old_days[old_price]
        day, total, late, last = crossing(padded, p, price)
        loss = crossing(padded, p*D(".95"), price)[0]
        print(f"{price/MS:.7f} ms, {day} days, {day/365.25:.2f} years, "
              f"{total} slots, {late} final, depth {last}, "
              f"prior {baseline} days, saved {1-day/baseline:.5%}, "
              f"vs 9M {1-day/HISTORICAL:.5%}, lower yield {loss/365.25:.2f} years")
    earlier_endpoints(stages, floor_ticks)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Calendar replay requires assertions")
    main()
