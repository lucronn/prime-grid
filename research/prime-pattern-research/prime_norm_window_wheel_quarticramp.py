"""Disjoint shallow releases with dependent shortages and a deeper main queue."""

from decimal import Decimal as D, localcontext
from itertools import accumulate, combinations, permutations, product
from json import loads
from math import exp, expm1, floor, log1p, prod, sqrt

from prime_norm_window_wheel_quarticdense import CACHE, fifo, prices, q
from prime_norm_window_wheel_quarticrecheck import BATCHES


KEY = ("native", 6)
CHARGES = prices(KEY, 109970845, 25)
REFERENCE = D("133710.14033")


def envelope(mean, quota, hazard, dispersion):
    if not quota:
        return 0.
    gap = mean-quota
    d = sqrt(gap*gap+dispersion*mean)
    c = (expm1(hazard*quota)-hazard*quota)/(quota*quota)
    denom = hazard-2*c*d
    z = quota if denom <= 0 else min(quota, hazard*d/denom)
    scale = (hazard*z+c*z*z)/(d+z)**2
    return scale*(dispersion*mean+(d-gap)**2)


def failure(streams):
    # Each stream supplies exp(H)-1 and an upper bound on E[exp(U)-1].
    ordered = sorted(((min(w/u, 1.), u) for u, w in streams if u), reverse=True)
    result = scale = 1.
    for relative, u in ordered:
        result += scale*relative*u
        scale *= 1+u
    return result/scale


def controls():
    checks = 0
    for a, b in combinations(range(10), 2):
        for prob in (.1, .5, .9):
            mean = a*prob+b*(1-prob)
            variance = prob*(1-prob)*(b-a)**2
            for quota in range(1, floor(mean)+1):
                for hazard in (.01, .2):
                    for fraction in (.95, 1.):
                        m = fraction*mean
                        if quota > m:
                            continue
                        actual = prob*expm1(hazard*max(0, quota-a))
                        assert actual <= envelope(m, quota, hazard, variance/mean)+1e-12
                        checks += 1
    caps = [.2, .4, .8]
    cases = list(product((0., 1.), repeat=3))
    strict = 0
    for mask in range(1, 1 << len(cases)):
        law = [x for i, x in enumerate(cases) if mask & (1 << i)]
        means = [sum(col)/len(law) for col in zip(*law)]
        actual = sum(prod(1+v*u for v, u in zip(row, caps)) for row in law)/len(law)
        upper = failure([(u, u*p) for u, p in zip(caps, means)])*prod(1+u for u in caps)
        assert actual <= upper+1e-12
        strict += actual > prod(1+p*u for p, u in zip(means, caps))+1e-12
    # Two record deficits with different costs cannot be charged as one weighted maximum.
    assert 2*1+1*(2-1) > max(2*1, 1*2)
    print("two-point checks, joint laws, independent shortcut fails", checks, 255, strict)


def starts(main):
    yield ()
    for first, width in product(range(52, main), (1, 2, 4, 8)):
        yield ((first, width),)
        for second, next_width in product(range(first+1, main), (2, 4, 8, 12)):
            yield ((first, width), (second, next_width))


def search(counts, main):
    prefix = [0]+list(accumulate(counts))
    primary, fixed, handoff = map(float, CHARGES)
    costs = {k: tuple(map(float, fifo.publication(k, .8))) for k in range(52, main+1)}
    hazards = {k: [0]+[-log1p(-k*float(q.EULER)/(4*q.last(j)+1)) for j in range(len(counts))]
               for k in costs}
    threshold = .5-float(fifo.LOSS)
    winners = {}
    for startup, util, cap in product(starts(main), (88, 92, 96, 98), (12, 16, 24, 32, "flat")):
        cpu = gpu = 0.
        endpoint = attempts = 0
        stream_start = quota = 0
        loss = hazard = 0.
        streams = []
        plan = []
        while endpoint < len(counts):
            opening = len(plan) < len(startup)
            if opening:
                depth, length = startup[len(plan)]
            else:
                depth = main
                setup, slope = costs[depth]
                if cap == "flat":
                    length = 16
                else:
                    length = max(2, min(cap, floor((gpu-cpu-setup)/slope)))
            setup, slope = costs[depth]
            length = min(length, len(counts)-endpoint)
            endpoint += length
            cpu += setup+length*slope
            gpu = max(cpu, gpu)
            n = prefix[endpoint]-prefix[stream_start]
            bound = n*153*util//(1000*depth)
            h = hazards[depth][endpoint]
            if not quota:
                first_h = h
            loss += h/first_h*envelope(n*15.3/depth, bound, first_h, 100.)
            per_test = (4*q.last(endpoint-1)-1)*primary
            available = bound-quota
            upper = failure(streams+[(expm1(hazard+h*available), loss)])
            if upper <= threshold:
                assert not opening
                lo, hi = 0, available
                while lo+1 < hi:
                    mid = (lo+hi)//2
                    if failure(streams+[(expm1(hazard+h*mid), loss)]) <= threshold:
                        hi = mid
                    else:
                        lo = mid
                plan.append((depth, endpoint, hi, bound))
                years = (gpu+hi*per_test+fixed+(attempts+hi)*handoff)/q.YEAR
                if len(startup) not in winners or years < winners[len(startup)][0]:
                    winners[len(startup)] = (years, util, cap, plan)
                break
            hazard += available*h
            gpu += available*per_test
            attempts += available
            quota = bound
            plan.append((depth, endpoint, available, bound))
            if opening:
                streams.append((expm1(hazard), loss))
                stream_start = endpoint
                quota = 0
                loss = hazard = 0.
    return winners


def verify(counts, plan, thinning=D(".9"), variance=D(100), rate=D(1)):
    # Decimal failure products and every possible ordering of the depth streams.
    streams = []
    previous = None
    end = 0
    for depth, last, slots, quota in plan:
        if previous != depth:
            start = end
            probability = D(1)
            loss = D(0)
            previous = depth
            streams.append(None)
        end = last
        base = 1-rate*depth*q.EULER/(4*q.last(last-1)+1)
        h = -base.ln()
        if probability == 1:
            first = h
        probability *= base**slots
        mean = thinning*17*sum(counts[start:last])/depth
        gap = mean-quota
        d = (gap*gap+variance*mean).sqrt()
        y = first*quota
        c = (y.exp()-1-y)/quota**2
        candidates = [D(quota)]
        if first > 2*c*d:
            candidates.append(min(D(quota), d/(1-2*c*d/first)))
        factor = max(z*(first+z*c)/(z+d)**2 for z in candidates)
        loss += h/first*factor*(variance*mean+(d-gap)**2)
        streams[-1] = (probability, min(loss, 1/probability-1))
    no_loss = prod(p for p, w in streams)
    upper = D("Infinity")
    for order in permutations(streams):
        # Reverse the product expansion: a stream's loss multiplies the remaining failures.
        total = D(0)
        tail = D(1)
        for p, w in reversed(order):
            tail *= p
            total += tail*w
        upper = min(upper, total)
    return 1-no_loss-upper-fifo.LOSS, upper


def calendar(plan, ns, charges=CHARGES):
    primary, fixed, handoff = charges
    release = D(0)
    arrivals = []
    end = slots = 0
    for depth, last, amount, quota in plan:
        setup, slope = fifo.publication(depth, ns)
        release += setup+slope*(last-end)
        arrivals.append(release)
        end = last
        slots += amount
    assert slots < 2**24
    fixed += slots*handoff
    squares = 0
    finish = D(0)
    for arrival, (_, last, amount, _) in reversed(list(zip(arrivals, plan))):
        squares += amount*(4*q.last(last-1)-1)
        finish = max(finish, arrival+squares*primary)
    return (finish+fixed)/q.YEAR, release/q.YEAR, squares*primary/q.YEAR, fixed/q.YEAR, squares


def study(counts):
    frozen = [(57, end, used-prev, quota)
              for (end, used, quota), prev in zip(BATCHES, [0]+[x[1] for x in BATCHES])]
    assert abs(calendar(frozen, .8)[0]-REFERENCE) < D(".00001")
    print("frozen under new bound", verify(counts, frozen))
    results = []
    for main in (57, 58):
        candidates = search(counts, main)
        for heads, (years, util, cap, plan) in sorted(candidates.items()):
            score, penalty = verify(counts, plan)
            assert score >= D(".5")
            k, end, used, quota = plan[-1]
            assert verify(counts, plan[:-1]+[(k, end, used-1, quota)])[0] < D(".5")
            timing = calendar(plan, .8)
            assert abs(float(timing[0])-years) < 1e-6
            print(main, heads, util, cap, len(plan), sum(row[2] for row in plan),
                  round(score, 12), round(penalty, 10), round(timing[0], 4))
            results.append((years, plan))
    _, best = min(results)
    years, published, gpu, fixed, squares = calendar(best, .8)
    print("best plan", best)
    print("cpu, gpu, fixed, idle, squares", *(round(x, 6) for x in
          (published, gpu, fixed, years-gpu-fixed)), squares)
    print("score, loss", verify(counts, best))
    for kwargs in ({"rate": D(".99")}, {"thinning": D(".88")}, {"variance": D(200)}):
        print("sensitivity", kwargs, round(verify(counts, best, **kwargs)[0], 10))
    print("1 ns calendar", round(calendar(best, 1)[0], 4))
    print("saved %, speed", round(100*(1-years/REFERENCE), 6), round(REFERENCE/years, 6))


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 44
        controls()
        data = next(values for mode, bits, raw, values in loads(CACHE.read_text()) if (mode, bits) == KEY)
        assert sum(data[:124]) == 9605893 and sum(data) == 15993105
        study(data)
