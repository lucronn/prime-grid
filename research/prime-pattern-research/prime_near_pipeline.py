"""Price nested prime-candidate screens under a fixed calendar budget."""

from decimal import Decimal as D
from fractions import Fraction as F
from functools import cache
from itertools import combinations_with_replacement
from math import ceil

from prime_near_depth import EGAMMA, HEIGHT, SIZE, YEAR, screen_seconds, supply, test_seconds


EARLIEST = 43
DEEPEST = 63
RESERVE_SECONDS = 75*86400
LAUNCH_CAP = 2_200_000
ROOT = D(".70019531")
MOMENTS = {j: supply(j) for j in range(EARLIEST, 65)}


def toy():
    """Exact expectation over all no-replacement paths, including short lists."""
    p = F(1, 7)
    seen = strict = short = 0
    for sizes in combinations_with_replacement(range(1, 9), 4):
        stages = sizes[::-1]
        last = sizes[0]

        @cache
        def fail(index, used):
            if index == 4:
                return F(1)
            allowed = [i for i in range(stages[index]) if not (used >> i & 1)]
            if not allowed:
                return F(1)
            return sum((1-p*(i < last))*fail(index+1, used | (1 << i))
                       for i in allowed)/len(allowed)

        actual = fail(0, 0)
        upper = F(1)
        for width in stages:
            upper *= 1-p*F(last, width)
        assert actual <= upper+p*max(0, 4-last)
        seen += 1
        if last >= 4:
            strict += actual < upper
            assert actual >= (1-p)**4
        else:
            short += 1
        fail.cache_clear()
    assert strict and 1-p > (1-p)**2
    print("nested toy schedules, strict full inequalities, short cases", seen, strict, short)


def random_lists():
    """Mix two-list laws and count ordered pairs directly, allowing empty lists."""
    p = F(1, 7)
    laws = [(a, d) for a in range(7) for d in range(a+1)]
    values = {}
    for a, d in laws:
        failure = F(1)
        if a == 1:
            failure = 1-p*d
        if a > 1:
            failure = sum((1-p*(i < d))*(1-p*(j < d))
                          for i in range(a) for j in range(a) if i != j)/(a*(a-1))
        values[a, d] = failure
    checked = wrong = 0
    for (a, d), (c, f) in combinations_with_replacement(laws, 2):
        if not a+c:
            continue
        mu = F(a+c, 2)
        alpha = F(d+f, a+c)
        sigma, sigma_final = F(abs(a-c), 2), F(abs(d-f), 2)
        ratio = ((F(d, a) if a else 0)+(F(f, c) if c else 0))/2
        assert ratio >= alpha-sigma*sigma_final/mu**2
        actual = (values[a, d]+values[c, f])/2
        factor = 1-p*alpha
        upper = factor**2+2*p*factor*sigma*sigma_final/mu**2
        upper += 2*p**2*((sigma+sigma_final)/mu)**2
        upper += p*(max(0, 2-d)+max(0, 2-f))/2
        assert actual <= upper
        wrong += actual > (1-p*ratio)**2 and min(a, c) >= 2
        checked += 1
    assert wrong
    print("random list laws, mean ratio product failures", checked, wrong)


def available(size, launch_cap, generation_ns, root_us):
    return {j: screen_seconds(j, row[3], root_us, generation_ns, size)
            +launch_cap+60*(j-EARLIEST+1) for j, row in MOMENTS.items()}


def schedule(ready, last_depth, step, end, count):
    """End excludes reserve and replay. Launches are as late as the budget permits."""
    placed = 0
    slots = {}
    for j in range(last_depth, EARLIEST-1, -1):
        capacity = max(0, int((end-ready[j])//step))
        total = min(count, capacity)
        if total > placed:
            slots[j] = total-placed
            placed = total
        if placed == count:
            break
    assert placed == count and sum(slots.values()) == count
    return slots


def success(size, slots, depth, *, execution=True, lower_rate=False, moments=MOMENTS):
    """Conditional independence is used only among final-depth survivors."""
    total = sum(slots.values())
    deep = slots.get(depth, 0)
    p = EGAMMA*depth/HEIGHT
    if lower_rate:
        p = D("3.6999")/(moments[depth][5]*HEIGHT*D(2).ln())
    variance = size+D("1.62e-10")*size**2
    mu = size*(moments[depth][4]-D("3e-18"))
    assert mu > total
    product = D(1)
    first = second = D(0)
    for j, count in slots.items():
        if j == depth:
            continue
        low, high = moments[j][-2:]
        minimum = size*(low-D("3e-18"))
        ratio = mu/(size*(high+D("3e-18")))
        factor = 1-p*ratio
        product *= factor**count
        first += count*p*variance/(minimum**2*factor)
        second += 2*count*variance.sqrt()/minimum
    optimistic = 1-(1-p)**total
    good_bound = 1-(1-p)**deep*(product*(1+first)+(p*second)**2/2)
    gap = mu-total
    drop_draw = optimistic*variance/(gap**2+variance)
    missing = p*variance/(4*gap)
    shortfall = min(drop_draw, missing)
    allowance = D(".002002") if execution else 0
    score = good_bound-shortfall-allowance-total*D(2)**-128
    return score, optimistic, drop_draw, missing


def secant(size, slots, depth, execution, *, moments=MOMENTS):
    """Charge all short scans and interpolate between no and full early losses."""
    total = sum(slots.values())
    early = total-slots.get(depth, 0)
    p = EGAMMA*depth/HEIGHT
    mu = size*(moments[depth][4]-D("3e-18"))
    var = size+D("1.62e-10")*size**2
    lost = D(0)
    for j, count in slots.items():
        if j != depth:
            low, high = moments[j][-2:]
            ratio = mu/(size*(high+D("3e-18")))-var/(size*(low-D("3e-18")))**2
            lost += count*(1-ratio)
    bad = var/(var+(mu-total)**2)
    floor = (1-bad)*(1-(1-p)**total)
    if early:
        floor -= lost*((1-p)**(total-early)-(1-p)**total)/early
    if execution:
        floor -= D(".002002")
    return floor-total*D(2)**-128, lost


def long_run(linear, generation_ns, lower_rate=False, *, depth=DEEPEST, root_us=ROOT):
    ready = available(SIZE, LAUNCH_CAP, generation_ns, root_us)
    primary, replay = test_seconds(linear)
    step = primary+1
    replay += 1

    def check(count, end):
        slots = schedule(ready, depth, step, end, count)
        return success(SIZE, slots, depth, lower_rate=lower_rate)[0]

    lo, hi = 2_000_000, LAUNCH_CAP
    while hi-lo > 1:
        mid = (lo+hi)//2
        if check(mid, ready[EARLIEST]+mid*step) >= D(".5"):
            hi = mid
        else:
            lo = mid
    end = ready[EARLIEST]+hi*step
    assert check(lo, end-step) < D(".5") <= check(hi, end)
    slots = schedule(ready, depth, step, end, hi)
    score, ideal, dropped, missing = success(SIZE, slots, depth, lower_rate=lower_rate)
    print("linear ms, generation ns, low density, immediate count, years, floor",
          linear*1000, generation_ns, lower_rate, hi, round((end+replay+RESERVE_SECONDS)/YEAR, 5),
          round(score, 12))
    if generation_ns == 10 and not lower_rate:
        print("launch counts", sorted(slots.items()))
        print("ideal and shortfall charges", round(ideal, 12), round(dropped, 12), round(missing, 12))
        alternative, lost = secant(SIZE, slots, depth, True)
        assert D(".4999") < alternative <= score
        print("secant, mean early loss cap", round(alternative, 12), round(lost, 4))
        extra = 0
        while alternative < D(".5"):
            extra += 1
            slots[depth] += 1
            alternative, _ = secant(SIZE, slots, depth, True)
            assert extra < 1000
        print("secant extra primaries, years, floor", extra,
              round((end+replay+RESERVE_SECONDS+step*extra)/YEAR, 4), round(alternative, 12))

    def backward(days):
        limit = days*86400-RESERVE_SECONDS-replay
        count = int((limit-ready[EARLIEST])//step)
        return check(count, limit)

    day = ceil((end+replay+RESERVE_SECONDS)/86400)
    low = day-365
    assert backward(low) < D(".5") <= backward(day)
    while day-low > 1:
        mid = (low+day)//2
        if backward(mid) >= D(".5"):
            day = mid
        else:
            low = mid
    print("adjacent days", day, round(day/D("365.25"), 5), round(backward(day-1), 12),
          round(backward(day), 12))
    return day


def year(linear, rate):
    size = 2**20
    ready = available(size, 16, 10, rate)
    primary, replay = test_seconds(linear)
    step = primary+1
    end = 365*86400-RESERVE_SECONDS-replay-1
    capacity = int((end-ready[EARLIEST])//step)
    assert 0 < capacity <= 16
    plans = []
    for last in range(EARLIEST, DEEPEST+1):
        if ready[last] > end-step:
            break
        for count in range(1, capacity+1):
            slots = schedule(ready, last, step, end, count)
            score, ideal, drop, miss = success(size, slots, last, execution=False)
            assert drop < miss and score < ideal
            plans.append((score, ideal, last, count, slots))
    score, ideal, last, count, slots = max(plans, key=lambda row: row[0])
    alternate, lost = secant(size, slots, last, False)
    assert score >= alternate > D(".999")*score
    print("annual secant percent, mean early loss cap", round(100*alternate, 12), round(lost, 6))
    print("annual linear ms, rate, final depth, tests, conditional percent, ideal percent",
          linear*1000, rate, last, count, round(100*score, 12), round(100*ideal, 12),
          sorted(slots.items()))


if __name__ == "__main__":
    toy()
    random_lists()
    for price in (D(0), D(".001")):
        for ns in (10, 20, 50):
            long_run(price, ns)
        long_run(price, 10, lower_rate=True)
        for rate in (ROOT, D(".57958984")):
            year(price, rate)
