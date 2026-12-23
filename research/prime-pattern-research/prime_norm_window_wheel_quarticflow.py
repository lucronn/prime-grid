"""Optimal adjacent screening calls on the fixed eight-delivery quartic queue."""

from collections import Counter
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from itertools import accumulate, combinations_with_replacement, product
from random import Random

import prime_norm_window_wheel_quarticlimbcost as limb


queue = limb.queue
TICKS = 100_000  # per nanosecond
SECOND = 10**9*TICKS
SETUP = 10_000*TICKS
DISPATCH = 100*TICKS
COUNTS = queue.COUNTS
YEAR = SECOND*limb.YEAR


def fees(mask, counts):
    active = mask | (mask << 1)
    return [count*DISPATCH if (active >> i)&1 else 0 for i,count in enumerate(counts)]


def cuts(counts, widths, costs, work, setup):
    """Unjoined CPU prefixes less GPU work strictly before each release."""
    result = []
    balance = 0
    for n, width, cost, service in zip(counts, widths, costs, work, strict=True):
        balance += cost+n*(setup+width)
        result.append(balance)
        balance -= service
    return result


def shares(limit, base, widths, counts, setup, mask, relaxed):
    """Maximize the prefix sum of joined calls at each feasible cut."""
    result = []
    cumulative = previous = 0
    for i, before in enumerate(base):
        spare = limit-before+setup*cumulative
        if spare < 0:
            return None
        joined = 0
        if mask & (1 << i):
            cap = counts[i] if relaxed else counts[i]-previous
            joined = min(cap,spare//widths[i+1])
        result.append(joined)
        previous = joined
        cumulative += joined
    return result


def optimum(base, widths, counts, setup, mask, relaxed):
    low, high = base[0]-1, max(base)
    while high-low > 1:
        mid = (low+high)//2
        if shares(mid,base,widths,counts,setup,mask,relaxed) is None:
            low = mid
        else:
            high = mid
    assert shares(low,base,widths,counts,setup,mask,relaxed) is None
    result = shares(high,base,widths,counts,setup,mask,relaxed)
    assert result is not None
    return high, result


def route(counts, joined):
    """Choose the earliest ordinals outside the preceding boundary's intervals."""
    ranges = [[]]
    for count, need in zip(counts, joined, strict=True):
        left = 0
        selected = []
        for start,end in [*ranges[-1], (count,count)]:
            assert left <= start <= end <= count
            take = min(need,start-left)
            if take:
                selected.append((left,left+take))
                need -= take
            left = end
        assert not need
        ranges.append(selected)
    assert not ranges[-1]
    return ranges


def active(bands, ordinal):
    return any(lo <= ordinal < hi for lo,hi in bands)


def simulate(ranges, actual, widths, costs, work, setup):
    """Simulate an increasing prime generator per pass, splitting at all events."""
    edges = set(actual) | {0}
    for bands in ranges:
        for lo,hi in bands:
            edges.update((lo,hi))
    edges = sorted(edges)
    prefix, durations, issued = [], [], []
    for i,n in enumerate(actual):
        duration = costs[i]
        calls = 0
        for lo,hi in zip(edges,edges[1:]):
            if lo >= n:
                break
            prior = i > 0 and lo < actual[i-1] and active(ranges[i],lo)
            joint = active(ranges[i+1],lo)
            assert not (prior and joint)
            if prior:
                continue
            width = widths[i]+(widths[i+1] if joint else 0)
            duration += (hi-lo)*(setup+width)
            calls += hi-lo
        issued.append(calls)
        durations.append(duration)
        prefix.append(sum(durations))
    finish = 0
    for ready,service in zip(prefix,work,strict=True):
        finish = max(finish,ready)+service
    return finish-sum(work), prefix, issued


def backward(limit, base, widths, counts, setup, mask):
    """Recover the componentwise least cumulative joins for an arbitrary span."""
    # Index i counts joins across the first i boundaries. At each cut there
    # must already be enough saved setups even with zero work advanced.
    needs = list(accumulate((max(0,(value-limit+setup-1)//setup) for value in base),max))
    cumulative = needs.copy()
    for i in range(len(base)-2,-1,-1):
        cap = counts[i] if mask & (1 << i) else 0
        required = max(needs[i],cumulative[i+1]-cap)
        numerator = base[i]-limit
        denominator = setup
        intervening = 0
        for j in range(i+1,len(base)):
            numerator += widths[j]*(cumulative[j]-intervening)
            denominator += widths[j]
            required = max(required,(numerator+denominator-1)//denominator)
            intervening += counts[j]
        assert required <= cumulative[i+1]
        cumulative[i] = required
    if cumulative[0]:
        return None
    return [b-a for a,b in zip(cumulative,cumulative[1:])]+[0]


def spans(base, widths, counts, setup, mask, low, high):
    while low < high:
        mid = (low+high)//2
        if backward(mid,base,widths,counts,setup,mask) is None:
            low = mid+1
        else:
            high = mid
    assert backward(high-1,base,widths,counts,setup,mask) is None
    chosen = backward(high,base,widths,counts,setup,mask)
    assert chosen is not None
    return high, chosen


def shortest(counts, joined):
    """Partition a padded prefix, selecting the shortest incoming runs first."""
    pieces = []
    result = [[]]
    end = 0
    for count, need in zip(counts,joined,strict=True):
        if count > end:
            pieces.append((0,end,count))
        end = count
        selected = []
        future = []
        for run,lo,hi in sorted(pieces):
            cut = lo+min(hi-lo,need)
            if cut > lo:
                selected.append((lo,cut))
                future.append((run+1,lo,cut))
                need -= cut-lo
            if cut < hi:
                future.append((0,cut,hi))
        assert need == 0
        pieces = future
        result.append(sorted(selected))
    return result


def replay_spans(ranges, actual, widths, costs, work, setup):
    """Explicit contiguous calls with missing leading intervals dropped."""
    edges = sorted(set(actual) | {0} | {x for bands in ranges for pair in bands for x in pair})
    times = costs.copy()
    calls = Counter()
    hits = [0]*len(actual)
    pending = [[0]*len(actual) for _ in actual]
    for lo,hi in zip(edges,edges[1:]):
        if lo >= actual[-1]:
            break
        start = next(i for i,n in enumerate(actual) if n > lo)
        while start < len(actual):
            end = start
            while active(ranges[end+1],lo):
                end += 1
            calls[start,end] += hi-lo
            times[start] += (hi-lo)*(setup+sum(widths[start:end+1]))
            for i in range(start,end+1):
                hits[i] += hi-lo
                for earlier in range(start,i):
                    pending[earlier][i] += hi-lo
            start = end+1
    assert hits == list(actual)
    finish = 0
    prefix = list(accumulate(times))
    for ready,service in zip(prefix,work,strict=True):
        finish = max(finish,ready)+service
    return finish-sum(work), prefix, calls, pending


def verify_spans(counts, widths, costs, work, setup, delay, joined):
    routes = shortest(counts,joined)
    direct, prefix, calls, pending = replay_spans(routes,counts,widths,costs,work,setup)
    assert direct == delay and sum(calls.values()) == sum(counts)-sum(joined)
    for i in range(len(counts)):
        extent = 0
        for j in range(i+1,len(counts)):
            extent += joined[j-1]-(counts[j-1] if j > i+1 else 0)
            assert pending[i][j] == max(0,extent)
    return routes,prefix,calls


def schedules(ns, rate, counts=COUNTS, generation=queue.GENERATE, squares=queue.WORK):
    assert list(counts) == sorted(counts) and len(counts) == len(queue.WIDTH)
    widths = [int(ns*TICKS)*w for w in queue.WIDTH]
    work = [units*rate for units in squares]
    pair, lower, optimum_span = None, None, None
    for mask in range(1 << (len(counts)-1)):
        costs = [g*TICKS+d for g,d in zip(generation,fees(mask,counts),strict=True)]
        base = cuts(counts,widths,costs,work,SETUP)
        bound, _ = optimum(base,widths,counts,SETUP,mask,True)
        if lower is None or bound < lower:
            lower = bound
        if pair is not None and bound > pair[0]:
            continue
        delay, joined = optimum(base,widths,counts,SETUP,mask,False)
        assert delay >= bound
        routes = route(counts,joined)
        direct, prefix, calls = simulate(routes,counts,widths,costs,work,SETUP)
        assert delay == direct and sum(calls) == sum(counts)-sum(joined)
        for i,cut in enumerate(prefix):
            extra = widths[i+1]*joined[i] if i+1 < len(counts) else 0
            formula = base[i]+sum(work[:i])+extra-SETUP*sum(joined[:i])
            assert cut == formula
        candidate = (delay,prefix[-1],mask,joined)
        if pair is None or candidate < pair:
            pair = candidate
        if optimum_span is not None and bound >= optimum_span[0]:
            continue
        exact, merges = spans(base,widths,counts,SETUP,mask,bound,delay)
        routes, published, calls = verify_spans(counts,widths,costs,work,SETUP,exact,merges)
        if optimum_span is None or exact < optimum_span[0]:
            optimum_span = (exact,published[-1],mask,merges,calls)
            for reduced in (counts[0],counts[-1]-1,0):
                clipped = [min(reduced,c) for c in counts]
                _,early,_,_ = replay_spans(routes,clipped,widths,costs,work,SETUP)
                assert all(a <= b for a,b in zip(early,published,strict=True))
    assert lower <= optimum_span[0] <= pair[0]
    return pair, lower, optimum_span


def partitions(counts,mask):
    """Enumerate every permitted partition separately for each tiny ordinal."""
    choices = []
    for ordinal in range(counts[-1]):
        first = next(i for i,n in enumerate(counts) if ordinal < n)
        options = []
        for bits in range(1 << (len(counts)-1)):
            if bits & ~mask or bits % (1 << first):
                continue
            intervals = []
            left = first
            for i in range(first,len(counts)):
                if not bits & (1 << i):
                    intervals.append((left,i))
                    left = i+1
            options.append(intervals)
        choices.append(options)
    return product(*choices)


def check_toys():
    rng = Random(20261220409)
    cases = groups = clipped = gaps = 0
    witness = None
    for counts in combinations_with_replacement(range(4),4):
        for mask in range(8):
            widths = [rng.randrange(1,9) for _ in counts]
            work = [rng.randrange(1,40) for _ in counts]
            costs = [rng.randrange(1,6) for _ in counts]
            setup = rng.randrange(3,13)
            base = cuts(counts,widths,costs,work,setup)
            best_pair = best_long = max(base)
            for batches in partitions(counts,mask):
                groups += 1
                times = costs.copy()
                pairs = True
                for intervals in batches:
                    for start,end in intervals:
                        times[start] += setup+sum(widths[start:end+1])
                        pairs &= end-start <= 1
                finish = 0
                for service,ready in zip(work,accumulate(times),strict=True):
                    finish = max(finish,ready)+service
                delay = finish-sum(work)
                best_long = min(best_long,delay)
                if pairs:
                    best_pair = min(best_pair,delay)
            delay, joined = optimum(base,widths,counts,setup,mask,False)
            lower, _ = optimum(base,widths,counts,setup,mask,True)
            assert delay == best_pair and lower <= best_long <= best_pair
            full, links = spans(base,widths,counts,setup,mask,lower,delay)
            assert full == best_long
            chains,published,_ = verify_spans(counts,widths,costs,work,setup,full,links)
            if lower < best_long:
                gaps += 1
                if witness is None:
                    witness = (counts,mask,widths,work,costs,setup,lower,best_long,best_pair)
            routes = route(counts,joined)
            direct, prefix, _ = simulate(routes,counts,widths,costs,work,setup)
            assert direct == delay
            for actual in combinations_with_replacement(range(4),4):
                if any(a > n for a,n in zip(actual,counts,strict=True)):
                    continue
                _, early, _ = simulate(routes,actual,widths,costs,work,setup)
                assert all(x <= y for x,y in zip(early,prefix,strict=True))
                _, partial, _, _ = replay_spans(chains,actual,widths,costs,work,setup)
                assert all(x <= y for x,y in zip(partial,published,strict=True))
                performed = []
                for i,n in enumerate(actual):
                    for ordinal in range(n):
                        if i and ordinal < actual[i-1] and active(routes[i],ordinal):
                            continue
                        performed.append((i,ordinal))
                        if active(routes[i+1],ordinal):
                            performed.append((i+1,ordinal))
                expected = [(i,q) for i,n in enumerate(actual) for q in range(n)]
                assert sorted(performed) == expected
                clipped += 1
            cases += 1
    # If a missing earlier ordinal still triggers a skip, the second job loses it.
    bad = route([2,2],[2,0])
    actual = [0,2]
    wrong = [q for q in range(actual[1]) if not active(bad[1],q)]
    assert not wrong and actual[1] == 2
    print("Tiny cases, partitions, clipped prefixes, strict relaxation gaps",cases,groups,clipped,gaps)
    print("Gap example",witness)


def main():
    assert COUNTS == sorted(COUNTS)
    with redirect_stdout(None):
        first = limb.verified("bbd3736e334a464b80252f0eeed18ae0")
        second = limb.verified("2a3db0a29f91420a8f1e202eada3676f",confirm=True)
        rates,build,setup = limb.matched_prices(first,second)
        prior = limb.prior_charge()
    origin = round(rates["limb"]*SECOND/100)*100
    assert abs(D(origin)/SECOND-rates["limb"]) <= D("5e-13")
    print("Primary seconds rounded",D(origin)/SECOND)
    print("Phase ns, % full reduction, old, adjacent, all spans, relaxed lower bound,",
          "saving % from old, CPU years, mask, longest span")
    for ns in map(D,("0.8","1.6","1.8","2")):
        old = queue.physical_times(queue.physical_calls(limb.MASK),
                                   lambda i,j: ns*sum(queue.WIDTH[i:j+1]))
        for pct in (0,1,5,10,20):
            rate = origin*(100-pct)//100
            rounded = dict(rates,limb=D(rate)/SECOND)
            charge = limb.charges((rounded,build,setup),prior)["limb"]
            _,old_years = queue.elapsed(old,charge)
            pair,lower,(delay,cpu,mask,joined,calls) = schedules(ns,rate)
            assert lower <= delay
            total = (sum(queue.WORK)*rate+(charge[1]+charge[2]*queue.inner.SLOTS)*SECOND)
            years = (total+delay)/YEAR
            floor = (total+lower)/YEAR
            assert years <= old_years
            print(ns,pct,round(old_years,4),round((total+pair[0])/YEAR,4),round(years,4),
                  round(floor,4),round(100*(1-years/old_years),6),round(cpu/YEAR,4),
                  mask,max(j-i+1 for i,j in calls))
            if ns == queue.CLOCK:
                print("Joins",joined,"gap above relaxed in years",round((delay-lower)/YEAR,6))
                print("Multi-interval calls",[(i+1,j+1,n) for (i,j),n in sorted(calls.items()) if i<j])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    with localcontext() as ctx:
        ctx.prec = 60
        check_toys()
        main()
