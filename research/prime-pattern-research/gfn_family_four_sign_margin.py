"""Bound the number and charge of ladders in the signed families' grouped sieve."""

from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import accumulate
from math import ceil, gcd, isqrt

from gfn_family_four_sign_horizon import HIGH, LOW, Q, N, bounds


RADIUS = 1_087_000
SCALAR_JOBS = 1_548_532
SIGNED_STOCK = (1_298_928, 1_737_056, 1_736_728)
PAIRS = 1_600_704
RETENTION = F(304, 683)
SCALAR_BILL = F("92111.947095")
SCALAR_LATE = F("1475.350246")+F("74.197121")
REST = SCALAR_BILL-SCALAR_LATE
WORKING = F("93490.705158")
YEAR = 31_557_600
RESERVE = F(25, 16)
SERVICE = 40*64*2_000_000_000


def last_scale(a, b):
    """Find the union endpoint of all three independent guard intervals."""
    for j in range(5):
        a, b = a*a+2*b*b, 2*a*b
        if j == 2:
            radius = a+2*b
    leading = (a, 3*a-4*b, 17*a-24*b)
    smallest = min(leading)
    width = (1000*5413)**2
    available = 995*Q
    # Only a proposal. Every upper and lower endpoint is checked as an integer.
    guess = int(((available*available)/(width*smallest))**(1/32))
    while width*smallest*(guess+1)**32 < available**2:
        guess += 1
    while width*smallest*guess**32 >= available**2:
        guess -= 1
    eighth = guess**8
    penalty = 1000*N*(2*radius*eighth+1)
    credit = available-penalty*(1, 3, 7)[leading.index(smallest)]
    assert credit > 0 and width*smallest*eighth**4 < credit**2
    return guess


def degrees():
    """Count incident unsigned geometries by direction and by scale, before strikes."""
    bounds()
    least = isqrt(isqrt(LOW//4))+1
    limit = RADIUS//least
    slope = RADIUS**2-LOW
    total = RADIUS**2+LOW
    by_direction = Counter()
    ends = ([0]*(RADIUS+3), [0]*(RADIUS+3))
    for major in range(1, limit+1):
        square = (slope*major)**2
        for positive, stop in ((True, isqrt(square//(2*total**2))),
                               (False, isqrt(2*square//total**2))):
            for minor in range(1, stop+1):
                if gcd(major, minor) != 1:
                    continue
                a, b = (major, minor) if positive else (minor, major)
                g = abs(a*a-2*b*b)
                stride = 1+a%2
                first = max(isqrt((LOW-1)//g), isqrt(g)//(2//stride))+1
                first += first%stride
                if first*a >= RADIUS or (RADIUS-first*a)**2 <= 2*(first*b)**2:
                    continue
                last = last_scale(a, b)
                last -= last%stride
                if last < first:
                    continue
                assert last**2*g <= HIGH
                by_direction[1+(last-first)//stride] += 1
                change = ends[stride-1]
                change[first] += 1
                change[last+stride] -= 1
    dense, evens = ends
    # Only even scales can be incident to an odd first coordinate.
    by_scale = Counter()
    high = 0
    for s, n in enumerate(accumulate(dense)):
        if s%2 == 0:
            high += evens[s]
        degree = n+(high if s%2 == 0 else 0)
        if degree:
            assert s <= 134_004 and degree > 0
            by_scale[degree] += 1
            largest = s
    assert largest == 134_004 and sum(by_direction.values()) == 92_951
    for counts in (by_direction, by_scale):
        assert sum(n*d for d, n in counts.items()) == 3_532_394
    return by_direction, by_scale


def needed(counts, demand):
    """Fractional knapsack by degree with an independently checked dual bound."""
    used = covered = 0
    for size in sorted(counts, reverse=True):
        if covered+size*counts[size] >= demand:
            take = ceil(F(demand-covered, size))
            result = used+take
            dual = sum(max(d-size, 0)*n for d, n in counts.items())
            assert (result-1)*size+dual < demand <= result*size+dual
            return result
        covered += size*counts[size]
        used += counts[size]
    raise ValueError("insufficient stock")


def toy():
    """All bipartite 3-by-3 subgraphs of a small triangular inventory."""
    graph = [(i, j) for i in range(3) for j in range(3) if i+j <= 2]
    axes = [Counter(Counter(edge[k] for edge in graph).values()) for k in range(2)]
    for mask in range(1, 1 << len(graph)):
        picked = [edge for j, edge in enumerate(graph) if mask & (1 << j)]
        for k, counts in enumerate(axes):
            assert len({edge[k] for edge in picked}) >= needed(counts, len(picked))


def overload(d, threshold):
    """Upper numerator for E[(H-t)+] over a vertex touching d unsigned geometries."""
    p, q = RETENTION.numerator, RETENTION.denominator
    delta = 2*d*p-q*threshold
    variance = 4*d*p*(q-p)
    # Common denominator 2*q*2^16, rounding each radical strictly up.
    return (delta << 16)+isqrt((delta*delta+variance) << 32)+1


def check_overload():
    """Two marginally equal signs with extreme and independent couplings."""
    p = RETENTION
    for both in (0, p*p, p):
        probs = [F(1)]
        for d in range(1, 8):
            nxt = [F(0)]*(len(probs)+2)
            for i, prob in enumerate(probs):
                for k, weight in enumerate((1-2*p+both, 2*(p-both), both)):
                    nxt[i+k] += prob*weight
            probs = nxt
            assert sum(probs) == 1 and all(u >= 0 for u in probs)
            for t in range(1, 2*d+1):
                excess = sum(w*max(h-t, 0) for h, w in enumerate(probs))
                assert excess*(2*p.denominator << 16) < overload(d, t)


def dynamic(counts, jobs, maximum):
    """Pick a degree threshold using raw counts alone, then certify its dual price."""
    squared_changes = sum(SIGNED_STOCK)+2*PAIRS
    tail = isqrt(27*squared_changes//2)+1
    assert 2*tail**2 > 27*squared_changes
    denom = 2*RETENTION.denominator << 16

    def floor_at(t):
        total = sum(n*overload(d, t) for d, n in counts.items())
        return F((jobs-tail)*denom-total, denom*t)

    # The exact excess bound is convex in t. Bisection only proposes a threshold.
    lo, hi = 1, maximum
    while lo < hi:
        mid = (lo+hi)//2
        if floor_at(mid) < floor_at(mid+1):
            lo = mid+1
        else:
            hi = mid
    t = lo
    count = ceil(floor_at(t))
    p = dec(RETENTION)
    excess = Decimal(0)
    for d, n in counts.items():
        diff = 2*d*p-t
        excess += n*(diff+(diff**2+4*d*p*(1-p)).sqrt())/2
    assert (count-1)*t+excess+tail < jobs
    assert dec(floor_at(t)) < (jobs-excess-tail)/t
    print("Dynamic threshold, excess, tail, required", t, round(excess, 6), tail, count)
    return count


def prime_floor():
    """Round the GRH estimate down with rational constants and integer square roots."""
    degree = 1 << 24
    windows = 356_472_542_425
    x = windows << 47
    y = 1 << 73
    assert (x-2**47)**8 < 2**683 <= x**8
    # ln(2) < .693148, pi > 3.14159. Use x < 2^86 throughout.
    log2 = F(693148, 10**6)
    pi = F(314159, 10**5)
    logx = 86*log2
    assert x < 2**86
    error = (logx/(2*pi)+2)*24*degree*log2+degree*(logx**2/(8*pi)+2+logx)
    numerator = x-y-(isqrt(x)+isqrt(y)+2)*error
    return ceil(numerator/(degree*logx))


def dec(value):
    return Decimal(value.numerator)/Decimal(value.denominator)


def price(joins, dirs, scales, jobs):
    """Charge the 22-square ladders only. Check both sides of each time threshold."""
    words = 18*22*(2*dirs+scales)
    raw = F(joins*words, SERVICE*YEAR)
    late = RESERVE*raw
    ratio = F(SCALAR_JOBS, jobs)
    room = SCALAR_BILL-REST/ratio
    fixed = REST*F(1, 10)
    thresholds = []
    for target, constant in ((SCALAR_BILL, 0), (SCALAR_BILL, fixed), (WORKING, 0)):
        tie = (target-late-constant)*ratio/(REST-constant)
        thresholds.append(tie)
        seconds = Decimal(joins)*Decimal(2*dirs+scales)*22*18*25/(16*SERVICE)
        for sign in (-1, 1):
            quote = dec(constant)+dec(REST-constant)*jobs*dec(tie+sign*F(1, 10**12))/SCALAR_JOBS
            assert sign*(quote+seconds/YEAR-dec(target)) > 0
    print("Directions, scales, unit count, raw years, reserved years, screen ratio to room",
          dirs, scales, words, *(round(dec(v), 7) for v in (raw, late, late/room)))
    print("Ties (scalar, 10% fixed, working)", *(round(dec(v), 9) for v in thresholds))


def compare():
    toy()
    check_overload()
    dirs, scales = degrees()
    joins = prime_floor()
    projected = [int(n*RETENTION) for n in SIGNED_STOCK]
    full_d, full_s = sum(dirs.values()), sum(scales.values())
    print("Axes, minimum joins, projected supply", full_d, full_s, joins, projected)
    for yield_ratio in (F(1), F(99, 100)):
        hazard = F(683, 675)*yield_ratio
        jobs = ceil(SCALAR_JOBS/hazard)
        assert (jobs-1)*hazard < SCALAR_JOBS <= jobs*hazard
        last = jobs-sum(projected[:2])
        assert 0 < last <= projected[2]
        print("Yield, jobs, k2, spare jobs at parity, gross tie", yield_ratio, jobs, last,
              SCALAR_JOBS-jobs, round(dec(F(SCALAR_JOBS, jobs)), 9))
        for signed in (jobs, ceil(jobs/RETENTION)):
            assert signed <= sum(SIGNED_STOCK)
            edges = max((signed+1)//2, signed-PAIRS)
            print("Signed demand, minimum unsigned edges", signed, edges)
            price(joins, needed(dirs, edges), needed(scales, edges), jobs)
        print("Survival sensitivity, all final signs known during screening")
        price(joins, dynamic(dirs, jobs, 128), dynamic(scales, jobs, 4096), jobs)
        print("All axes, dropping unused scales")
        price(joins, full_d, full_s, jobs)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable geometry and price checks")
    with localcontext() as context:
        context.prec = 55
        compare()
