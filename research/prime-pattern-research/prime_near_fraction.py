"""Reprice fractional near-square sieve depths on one fixed CPU/GPU calendar."""

from dataclasses import dataclass
from decimal import Decimal as D
from functools import cache
from math import factorial
from sys import argv

from prime_near_depth import EGAMMA, HEIGHT, LN2, SIZE, YEAR, test_seconds
from prime_near_pipeline import EARLIEST, LAUNCH_CAP, RESERVE_SECONDS, schedule
from prime_near_snapshots import checkpoints, prefix, probability, rates, theta_error
from prime_near_wide import verify_panels


BASE = EARLIEST+23*64
VAR = SIZE+D("1.62e-10")*SIZE**2
PAD = D("2e-16")
OLD = (51085560, 58660699)


def pilot(default, wide):
    verify_panels(default, 66, [("TF66", 2**66, -1, 256)])
    panels = [(f"{i} x 2^64", i*2**64, -1, 2048) for i in (8, 9, 11, 16)]
    panels.append(("transition", 2**66, 1, 256))
    return max(D("1.42431641"), verify_panels(wide, 68, panels))


def supply_check():
    w = D("67.5")
    t = w*LN2
    error = (12*D("2.072")/(8192*26*LN2)+theta_error(43*LN2, t, 210)
             +D(2)/(2**26-2))
    mass = D("3.046")
    assert error < D(".000236")
    assert D(602572685212723356)/2**58+(w/26).ln()+error < mass
    assert D(2)**w/(2*t)*D("1.032") < 2**61
    rounding = sum(D(2)**(63*r-2040)/factorial(r) for r in range(33))
    assert rounding < D(2)**-130
    single = mass**32/factorial(32)+rounding
    pair = (2*mass)**33/factorial(33)+rounding
    assert single < D("3e-18") and pair+2*single < D("1.62e-10")
    assert D("6e-18")*w/D("2.995") < PAD
    gap = SIZE*(D("2.995")/w-D("3e-18"))-LAUNCH_CAP
    print("product error, single, pair allowance, minimum gap, risk",
          round(error, 12), float(single), float(pair+2*single), int(gap), round(VAR/gap**2, 9))


def releases(rate, generation_ns):
    size, cap, ready, limits = checkpoints(64, 66)
    assert size == SIZE and cap == LAUNCH_CAP and max(ready) == BASE
    additions = [2**66+i*2**60 for i in range(1, 65)]
    additions.extend(2**67+i*2**61 for i in range(1, 27))
    setup = 3600+60+6*SIZE*D("5e-8")
    for j, cutoff in enumerate(additions, 1):
        index = BASE+j
        assert cutoff-limits[index-1] >= 2**60 and cutoff % 2**19 == 0
        emitted = prefix(cutoff).upper_count-prefix(2**66).lower_count
        ready[index] = (ready[BASE]+j*setup+D(cutoff-2**66)*generation_ns/2/10**9
                        +emitted*(rate*D("1e-6")+D("1e-7")))
        assert ready[index] > ready[index-1]
        limits[index] = cutoff
    assert len(limits)*176 <= 384*2**10
    return ready, limits


@cache
def weight(cutoff):
    """Coefficients for the first two power sums of the common-factor ratios."""
    s = D(cutoff).ln()
    a = s*(1-(1/s+3/(2*s*s))/210-D(2)/(cutoff-2))
    mean = SIZE*prefix(cutoff).lower_survival
    return a, s, a*a, a*s, s*s, VAR/mean**2, 2/mean


@dataclass(frozen=True)
class End:
    log: D
    depth: D
    rate: D
    lower_mean: D


@cache
def endpoint(cutoff, low):
    t = D(cutoff).ln()
    bounds = prefix(cutoff)
    depth = t/LN2
    density = EGAMMA*depth/HEIGHT
    if low:
        density = D("3.6999")/(bounds.upper_survival*HEIGHT*LN2)
    return End(t, depth, density, SIZE*bounds.lower_survival)


def score(end, total, early, sums, mode):
    """Enclose the product in one pass over all eligible publication choices."""
    a, s, aa, cross, ss, slope, curvature = sums
    t, p = end.log, end.rate
    c = 1/t
    d = (1/t-1/(2*t*t))/(210*t)
    first = c*a+d*s-early*PAD
    second = c*c*aa+2*c*d*cross+d*d*ss-2*PAD*first-early*PAD**2
    gap = end.lower_mean-total
    assert gap > 0 and 0 < second <= first <= early < total
    bad = VAR/(gap*gap+VAR)
    fail = (1-p)**total
    late = (1-p)**(total-early)
    debit = D(".002002")+total*D(2)**-128
    if mode == "secant":
        value = (1-bad)*(1-fail)-(late-fail)*(early-first+slope)/early-debit
        return value, value
    short = min((1-fail)*bad, p*VAR/(4*gap))
    exponent = -p*first-p*p*second/2
    upper = exponent.exp()*(1+p*slope/(1-p))
    lower = (exponent-early*p**3/(3*(1-p))).exp()*(1+p*slope)
    fixed = 1-late*VAR*(p*curvature)**2/2-short-debit
    return fixed-late*upper, fixed-late*lower


def crossing(ready, limits, linear_ms, mode):
    primary, replay = test_seconds(D(linear_ms)/1000)
    step = primary+1
    reserve = RESERVE_SECONDS+replay+1
    last = max(ready)
    low = mode == "low"

    def plan(day, verify=False, *, latest=False):
        budget = day*86400-reserve
        total = int((budget-ready[EARLIEST])//step)
        assert 0 < total <= LAUNCH_CAP
        slots = schedule(ready, last, step, budget, total)
        early = 0
        sums = [D(0)]*7
        scores = []
        compare_earlier = verify and mode == "central" and last > BASE
        if compare_earlier:
            free = 1-(1-EGAMMA*65/HEIGHT)**total-D(".002002")
            assert free < D(".5")
        for index in sorted(slots):
            if index >= BASE or (compare_earlier and index > BASE-64):
                end = endpoint(limits[index], low)
                floor, ceiling = score(end, total, early, sums, mode)
                scores.append((floor, ceiling, index, total-early))
            count = slots[index]
            early += count
            for i, term in enumerate(weight(limits[index])):
                sums[i] += count*term
        assert early == total and scores and BASE in slots
        floor, ceiling, chosen, deep = scores[-1] if latest else max(scores)
        if not latest:
            assert max(item[1] for item in scores)-floor < D("1e-11")
        if verify or floor <= D(".5") <= ceiling:
            cutoff = limits[chosen]
            end = endpoint(cutoff, low)
            fixed_slots = schedule(ready, chosen, step, budget, total)
            assert fixed_slots[chosen] == deep
            conditional = rates(end.depth, limits, True, final=cutoff)
            exact = probability(end.depth, SIZE, conditional, fixed_slots, chosen,
                                final=cutoff, density=end.rate)[mode == "secant"]
            assert floor-D("1e-44") <= exact <= ceiling+D("1e-44")
            if not latest:
                assert all(item[1] < exact for item in scores if item[2] != chosen)
            floor = exact
            if verify:
                print("day, chosen, latest, primaries, deep, score", day, chosen-BASE,
                      scores[-1][2]-BASE, total, deep, round(floor, 14))
        return floor, chosen

    lo = OLD[linear_ms]-2_000_000
    hi = OLD[linear_ms]+200_000
    assert plan(lo)[0] < D(".5") <= plan(hi)[0]
    while hi-lo > 1:
        mid = (lo+hi)//2
        if plan(mid)[0] < D(".5"):
            lo = mid
        else:
            hi = mid
    previous, _ = plan(lo, True)
    best, index = plan(hi, True)
    assert previous < D(".5") <= best
    if mode == "central" and last > BASE:
        current = max(j for j in ready if ready[j]+step+reserve <= hi*86400)
        if current != index:
            first, end_day = hi, hi+365
            assert ready[current+1]+step+reserve > end_day*86400
            assert plan(first, latest=True)[0] < D(".5") <= plan(end_day, latest=True)[0]
            while end_day-first > 1:
                mid = (end_day+first)//2
                if plan(mid, latest=True)[0] < D(".5"):
                    first = mid
                else:
                    end_day = mid
            print("latest only")
            assert plan(first, True, latest=True)[0] < D(".5")
            assert plan(end_day, True, latest=True)[0] >= D(".5")
    final = limits[index]
    end = endpoint(final, low)
    print("ms, mode, years, saved, depth, sieve years, mean bounds", linear_ms, mode,
          round(hi/D("365.25"), 5), round((OLD[linear_ms]-hi)/D("365.25"), 5),
          round(end.depth, 9), round(ready[index]/YEAR, 5), round(end.lower_mean, 3),
          round(SIZE*prefix(final).upper_survival, 3))
    return hi


def price(rate):
    supply_check()
    for ns, multiple in ((20, 1), (50, 1), (20, 2)):
        ready, limits = releases(rate*multiple, ns)
        print("generation ns, us per emission, TF67 and last release years", ns, rate*multiple,
              round(ready[BASE+64]/YEAR, 5), round(ready[max(ready)]/YEAR, 5))
        for ms in (0, 1):
            if (ns, multiple) == (20, 1):
                reference = {i: ready[i] for i in ready if i <= BASE}
                assert crossing(reference, limits, ms, "central") == OLD[ms]
            assert crossing(ready, limits, ms, "central") <= OLD[ms]
            if (ns, multiple) == (20, 1):
                for mode in ("secant", "low"):
                    crossing(ready, limits, ms, mode)


if __name__ == "__main__":
    if len(argv) != 3:
        raise SystemExit("pass the 66- and 68-bit pilots, or --rate MICROSECONDS")
    if argv[1] == "--rate":
        price(D(argv[2]))
    else:
        print("continuation rate", pilot(*argv[1:]))
