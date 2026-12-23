"""Annual cutoff optimization on one fixed, hidden final survivor list."""

from bisect import bisect_right
from collections import Counter
from decimal import Decimal as D
from functools import cache

from prime_near_depth import EGAMMA, HEIGHT, test_seconds
from prime_near_pipeline import RESERVE_SECONDS
from prime_near_snapshots import checkpoints, prefix, probability, rates


SIZE = 2**20
STEP = 2**23
MID = 2**50
END = 2**51
FIRST = 2**43
BASE = D("0.57958984e-6")
WIDE = D("1.03027344e-6")
OTHER = D("0.70019531e-6")
PUBLICATION = 60+6*SIZE*D("5e-8")
UPFRONT = 1000+16+D(SIZE)/1000
VAR = SIZE+D("1.62e-10")*SIZE**2
MEAN = SIZE*prefix(END).lower_survival
PRIME = EGAMMA*51/HEIGHT


@cache
def work(cutoff, price):
    """Cumulative screen bill before the individual publication overheads."""
    upper = prefix(cutoff).upper_count
    if cutoff <= MID:
        roots = (BASE+D("1e-7"))*min(upper, prefix(MID).upper_count)
    else:
        roots = (price+D("1e-7"))*upper-(price-BASE)*prefix(MID).lower_count
    return UPFRONT+D("5e-9")*cutoff+roots


@cache
def deepest(deadline, releases, price):
    budget = deadline-releases*PUBLICATION
    left, right = FIRST//STEP, END//STEP
    assert work(FIRST, price) <= budget < work(END, price)
    while right-left > 1:
        middle = (left+right)//2
        if work(middle*STEP, price) <= budget:
            left = middle
        else:
            right = middle
    assert work(left*STEP, price) <= budget < work(right*STEP, price)
    return left*STEP


@cache
def contribution(cutoff):
    """One early slot of the nested product, including both variance terms."""
    ratio, low = rates(51, {cutoff: cutoff}, True)[cutoff]
    mean = SIZE*low
    assert mean > 60000 and ratio > D(".84")
    factor = 1-PRIME*ratio
    return (factor, PRIME*VAR/(mean**2*factor),
            2/mean, 1-ratio+VAR/mean**2)


def scores(plan):
    n = len(plan)
    product = D(1)
    first = second = missed = D(0)
    for cutoff in plan:
        factor, slope, curvature, miss = contribution(cutoff)
        product *= factor
        first += slope
        second += curvature
        missed += miss
    ideal = 1-(1-PRIME)**n
    gap = MEAN-n
    bad = VAR/(VAR+gap**2)
    shortfall = min(ideal*bad, PRIME*VAR/(4*gap))
    sampling = D(n)/2**128
    success = 1-product*(1+first)-VAR*(PRIME*second)**2/2-shortfall-sampling
    secant = (1-bad)*ideal-ideal*missed/n-sampling
    assert 0 < secant <= success < ideal
    return success, secant


def controls(times):
    size, _, ready, limits = checkpoints(64, 50)
    assert size == SIZE and len(ready) == 449
    releases = list(ready)
    posted = list(ready.values())
    selected = [releases[bisect_right(posted, t)-1] for t in times]
    reference = tuple(limits[j] for j in selected)
    assert all(ready[j] <= t for j, t in zip(selected, times, strict=True))
    original = probability(50, SIZE, rates(50, limits, True),
                           Counter(selected), releases[-1])[0]
    assert reference.count(MID) == 2
    return reference, original, len(ready)


def last_only(times, reference, releases, price):
    choices = [reference]
    for i, deadline in enumerate(times):
        cutoff = deepest(deadline, releases+1, price)
        if cutoff > MID:
            choices.append(reference[:i]+(cutoff,)*(len(times)-i))
    return max(choices, key=scores)


def grouped_plans(times, price):
    """Every partition of chronologically ordered launches into release blocks."""
    for mask in range(1 << (len(times)-1)):
        plan = []
        used = 0
        for i, deadline in enumerate(times):
            if i == 0 or mask & (1 << (i-1)):
                used += 1
                cutoff = deepest(deadline, used, price)
                assert not plan or cutoff > plan[-1]
            plan.append(cutoff)
        yield tuple(plan)


def show(label, plan):
    success, secant = scores(plan)
    print(label, *(round(x*100, 12) for x in (success, secant)),
          "last block", plan[-1]//STEP)


def annual(linear_ms):
    primary, replay = test_seconds(D(linear_ms)/1000)
    step = primary+1
    horizon = 365*86400-RESERVE_SECONDS-replay-1
    count = int(horizon//step)
    times = tuple(horizon-j*step for j in range(count, 0, -1))
    assert 0 < count <= 16 and times[0] >= work(FIRST, WIDE)+PUBLICATION
    reference, original, releases = controls(times)
    assert round(100*original, 12) == (D(".000261211042"), D(".000210110093"))[linear_ms]
    print("linear ms, launches, first/last seconds, original percent",
          linear_ms, count, times[0], times[-1], round(100*original, 12))
    show("reference", reference)
    for price in (WIDE, OTHER):
        single = last_only(times, reference, releases, price)
        plans = sorted(grouped_plans(times, price), key=scores, reverse=True)
        best = plans[0]
        capped = max((tuple(min(x, MID) for x in plan) for plan in plans), key=scores)
        assert (len(plans) == 2**(count-1) and len(set(best)) == count
                and scores(best)[0] > scores(plans[1])[0])
        assert scores(best)[1] > max(1-(1-PRIME)**(count-1), scores(reference)[0])
        assert scores(best)[0] > scores(single)[0] > scores(reference)[0]
        assert scores(best)[0] < D(".002002")
        print("rate, partitions", price*10**6, len(plans))
        show("one more", single)
        show("cap", capped)
        show("best", best)
        print("endpoint units", *(x//STEP for x in best))
        print("gap to next publication seconds",
              work(best[-1]+STEP, price)+count*PUBLICATION-times[-1])


if __name__ == "__main__":
    assert MEAN > 60000 and VAR < 1050000 and PRIME < D("3e-7")
    for cost_ms in (0, 1):
        annual(cost_ms)
