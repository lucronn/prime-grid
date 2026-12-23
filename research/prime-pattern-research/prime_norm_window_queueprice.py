"""Queue-price sensitivity on the existing reciprocal prime panels."""

from collections import Counter
from contextlib import redirect_stdout
from decimal import Decimal as D
from functools import lru_cache
from io import StringIO
from math import ceil, log

from prime_near_precision import Stage
import prime_norm_window_directblocks as blocks
import prime_norm_window_reciprocal as direct


PLANS = (blocks.OLD, blocks.BOUNDARY[0])
PRICES = (5, 8, 10, 15, 20, 40, 80)
RATIOS = (.25, .5, .75, 1, 1.5, 2, 3, 4, 5, 6, 8)
WHEEL = blocks.WHEEL
BASE = direct.calendar(1, 58, True)
BANDS = [(s.cutoff, s.cutoff-p.cutoff) for p, s in zip(BASE, BASE[1:])
         if s.cutoff > blocks.START]


@lru_cache(None)
def components(config, end, width):
    flags, limit, ring = config
    assert ring == 2**18 and limit**2 < blocks.START
    assert blocks.BUCKET < limit < 2**32-flags
    assert blocks.capacity(config) <= 2**32
    positions = width//WHEEL
    scale = (positions+1)*blocks.STREAMS/width
    base, visits, marks = blocks.components(config, end, width)
    s = log(limit)
    t = log(end)/2
    q = log(1.782*(t+.5/t)/(1.781*(s-.5/s)))+blocks.COUNT/positions
    extra = 0
    if flags == PLANS[1][0]:
        assert limit >= 2**20
        extra = 8*82025*4*(1/flags+1/positions)
    constant = base+visits+marks+scale*(extra-40*q)

    # Recompute on the entire band directly, retaining the extra
    # integer per stream and the exact number of record passes.
    count = ceil(limit/s*(1+1.5/s))
    raw = 3*positions+10_000*(positions/blocks.BUCKET+1)
    raw += 10*width/(blocks.STREAMS*log(width/WHEEL))
    raw += 8*(count+(4*82025 if extra else 0))*(positions/flags+1)
    raw += 1.5*(positions*log(1.782*(s+.5/s)*blocks.STREAMS/WHEEL)+count)
    assert abs(raw*scale/positions-constant) < 1e-12
    assert q > 0
    return constant, scale*q


def plan_cost(config, price, band):
    constant, slope = components(config, *band)
    return constant+price*slope


def releases(config, price, last):
    previous = saved = 0
    stages = []
    for stage in BASE:
        end = stage.cutoff
        if end > last:
            break
        if end > blocks.START:
            width = end-previous
            cost = plan_cost(config, price, (end, width))
            ticks = ceil(10*cost+1e-10)
            if price == 40 and config in PLANS:
                mode = 1 if config == PLANS[0] else "tiled"
                assert ticks == blocks.rate(config, mode, (end, width))
            saved += width*(48-ticks)
        actual = Stage(end, stage.log_b, stage.ticks-saved)
        assert not stages or actual.ticks > stages[-1].ticks
        stages.append(actual)
        previous = end
    return stages


def breakpoints():
    values = []
    for band in BANDS:
        first, second = [components(plan, *band) for plan in PLANS]
        a, u = first
        b, v = second
        assert u > v > 0 and b > a
        point = (b-a)/(u-v)
        values.append((point, u/v, (b-a)/v))
        assert abs(plan_cost(PLANS[0], point, band)-plan_cost(PLANS[1], point, band)) < 1e-12
    print("range common, ratio, offset", [(min(c), max(c)) for c in zip(*values)])
    for price in (0, 5, 8, 10, 12.378, 12.379, 12.380, 12.381, 12.382, 15, 20, 40, 80):
        signs = Counter()
        for band in BANDS:
            a, b = [ceil(10*plan_cost(p, price, band)+1e-10) for p in PLANS]
            signs[(a > b)-(a < b)] += 1
        print("rate and cheaper 8, equal, cheaper 20", price, signs[-1], signs[0], signs[1])


def select(plan, price, last):
    flags, _, ring = plan
    candidates = []
    for ratio in RATIOS:
        config = flags, int(flags*ratio), ring
        if blocks.capacity(config) >= 2**32:
            continue
        cost = sum(width*plan_cost(config, price, (end, width))
                   for end, width in BANDS if end <= last)
        candidates.append((cost, config))
    assert any(b == plan for _, b in candidates)
    return min(candidates)[1]


def boundary(stages):
    step = direct.path(0)[0]
    # Publication is increasing, ideal length nonincreasing.
    low, high = 0, len(stages)
    while high-low > 1:
        mid = (high+low)//2
        if stages[mid].ticks <= step*direct.ideal(stages[mid]):
            low = mid
        else:
            high = mid
    assert stages[low].ticks <= step*direct.ideal(stages[low])
    if high < len(stages):
        assert stages[high].ticks > step*direct.ideal(stages[high])
    return low+1


def evaluate(config, stages, price, verbose):
    with redirect_stdout(StringIO()) as data:
        days = tuple(direct.crossing(stages, ms, True) for ms in (0, 1))
    if verbose:
        print(data.getvalue().rstrip())
    print("layout", config[0]//2**20, config[1]/config[0],
          "rss", blocks.capacity(config), "published", round(stages[-1].ticks/direct.YEAR, 2),
          "days", *days, "years", *(round(x/365.25, 4) for x in days))
    if price == 40 and config in PLANS:
        assert days == ((50456702, 50456796) if config == PLANS[0] else (50420074, 50420168))
    return days


def compare(old, new):
    for a, b in zip(old, new):
        print("saved years, percent, speed", f"{(a-b)/365.25:.5f}",
              f"{100*(a-b)/a:.6f}", f"{a/b:.9f}")


def main():
    blocks.replay()
    breakpoints()
    for price in PRICES:
        pair = [releases(p, price, direct.LAST) for p in PLANS]
        ends = [boundary(grid) for grid in pair]
        count = min(ends)
        last = BASE[count-1].cutoff
        print("fixed", price, "affordable", ends, "last", last,
              "next", BASE[count].cutoff if count < len(BASE) else None)
        fixed = [evaluate(plan, seq[:count], price, price == 8)
                 for plan, seq in zip(PLANS, pair)]
        compare(*fixed)
        if price in (5, 8, 20, 40):
            print("retuned", price, "heuristic ratio", (price-1.5)/8)
            tuned = []
            for i, plan in enumerate(PLANS):
                pick = select(plan, price, last)
                if pick == plan:
                    print("same", plan[0]//2**20)
                    tuned.append(fixed[i])
                    continue
                schedule = releases(pick, price, last)
                assert boundary(schedule) == count
                tuned.append(evaluate(pick, schedule, price, False))
            compare(*tuned)


if __name__ == "__main__":
    main()
