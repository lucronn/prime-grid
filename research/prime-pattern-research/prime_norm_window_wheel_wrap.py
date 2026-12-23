"""Pairwise-independent wrapped ranks, two unary tables and cost comparisons."""

from bisect import bisect_left, insort
from collections import Counter, defaultdict
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from heapq import merge
from itertools import combinations, permutations, product
from math import comb, gcd, isqrt, prod

getcontext().prec = 60
P1_LO = D(13_404_079_617)/10**17
P1_HI = D(13_404_080_092)/10**17
P2_LO = D(14_288_242_377)/10**17
RAW = D(".000413114323")
SCREENED = D(".000426523282") * P1_HI/P2_LO
COST = 75*86400+1+2*(1+332_192_807*D(".0066899224"))+110_880_932*D(".005")
YEAR = 31_557_600
SEED = (2*221_461_838+3*86+7)//8
EXTRA_PRIMES = 3_982_565


def rank_strikes(base, scale, v, w, primes, n, stats):
    """Reject ranks at the remaining wheel primes using just the affine residue."""
    struck = set()
    for p in primes:
        offset = (72*(base+scale*v)+17) % p
        slope = 72*scale*w % p
        if slope:
            rank = -offset*pow(slope, -1, p) % p
            if rank < n:
                struck.add(rank)
        elif not offset:
            struck.update(range(n))
            stats["whole-prime strikes"] += 1
        stats["local strikes"] += 1
    return struck


def sweep(base, scale, v, w, period, n, xs, zs, stats):
    """Sweep descending f, maintaining g in the sliding annulus with sorted tags."""
    t0 = base + scale*v
    common = gcd(w, period)
    modulus = period//common
    unit = scale*common
    inverse = pow(w//common, -1, modulus) if modulus > 1 else 0
    width = scale*period
    assert modulus == 1 or modulus > n
    active = defaultdict(list)
    lo = hi = 0
    found = []
    for f, x in xs:
        while hi < len(zs) and zs[hi][0]+f < base+width:
            g, z = zs[hi]
            q, low = divmod(-g, unit)
            insort(active[low], (q*inverse % modulus, z))
            hi += 1
        while lo < hi and zs[lo][0]+f < base:
            g, z = zs[lo]
            q, low = divmod(-g, unit)
            active[low].remove((q*inverse % modulus, z))
            lo += 1
        q, low = divmod(f-t0, unit)
        tag = q*inverse % modulus
        group = active.get(low, [])
        first = tag-min(n, modulus)+1
        intervals = [(max(0, first), tag+1)]
        if first < 0:
            intervals.append((first+modulus, modulus))
        for a, b in intervals:
            left = bisect_left(group, (a,))
            right = bisect_left(group, (b,))
            for other, z in group[left:right]:
                rank = (tag-other) % modulus
                if modulus == 1:
                    found.extend((i, x, z) for i in range(n))
                else:
                    found.append((rank, x, z))
                    stats["wrapped tag hits"] += other > tag
        stats["horizontal visits"] += 1
    return sorted(found)


def panel(stats):
    for lower, upper, extra, n in ((5, (7,), 1, 5), (5, (7,), 7, 4),
                                   (35, (11, 13), 1, 6)):
        period = prod(upper)*extra
        base0, dyadic = 11, 2
        scale = dyadic*lower
        good = [c for c in range(lower) if gcd(72*(base0+dyadic*c)+17, lower) == 1]
        for i, j in combinations(range(n), 2):
            assert gcd(j-i, period) == 1
            pairs = {((v+i*w) % period, (v+j*w) % period)
                     for v, w in product(range(period), repeat=2)}
            assert len(pairs) == period**2
            fixed = {((v+i) % period, (v+j) % period) for v in range(period)}
            assert len(fixed) == period
            stats["independent pairs"] += len(pairs)
        starts = range(period) if period == 7 else (0, 1, period//2, period-1)
        slopes = range(period) if period <= 49 else (0, 1, 2, 11, 13, 22, 26, 64, 142)
        for c in (good[0], good[-1]):
            base = base0+dyadic*c
            width = scale*period
            bound = 2*(base+width)
            radius = isqrt(bound)+1
            xs = sorted(((2*x*x+x, x) for x in range(-radius, radius+1)
                         if 2*x*x+x < bound), reverse=True)
            zs = sorted((9*z*z-2*z, z) for z in range(-radius, radius+1)
                        if 9*z*z-2*z < bound)
            by_level = defaultdict(list)
            for (f, x), (g, z) in product(xs, zs):
                by_level[f+g].append((x, z))
            for v, w in product(starts, slopes):
                target = [base+scale*((v+i*w) % period) for i in range(n)]
                strikes = rank_strikes(base, scale, v, w, upper, n, stats)
                assert strikes == {i for i, t in enumerate(target) if gcd(72*t+17, prod(upper)) > 1}
                truth = sorted((i, x, z) for i, t in enumerate(target) for x, z in by_level[t])
                got = sweep(base, scale, v, w, period, n, xs, zs, stats)
                assert got == truth
                assert [a for a in got if a[0] not in strikes] == [
                    a for a in truth if gcd(72*target[a[0]]+17, prod(upper)) == 1]
                stats["nonunit slopes"] += gcd(w, period) > 1
                stats["zero slopes"] += w == 0
                stats["labels"] += n
                stats["site records"] += len(truth)
                stats["lost wrap"] += sum(t != base+scale*(v+i*w) for i, t in enumerate(target))
                stats["ignored gcd inverse failures"] += w != 0 and gcd(w, period) > 1
                stats["deleted annulus extras"] += sum(len(by_level[t+width]) for t in target)
    for key in ("zero slopes", "ignored gcd inverse failures", "lost wrap", "wrapped tag hits",
                "whole-prime strikes", "deleted annulus extras"):
        assert stats[key]


def priority_controls(stats):
    """Permuted heap order, the loss probability and sharp quadratic contact."""
    active = {0, 1, 3, 4}
    for cap in (1, 2, 3):
        for winners in ({3}, {0, 1}, {0, 3, 4}):
            missed = 0
            for order in permutations(range(6)):
                keys = {value: j for j, value in enumerate(order)}
                queues = [sorted((keys[i], i) for i in active if i//2 == start)
                          for start in range(3)]
                merged = [i for _, i in merge(*queues)]
                assert merged == [i for i in order if i in active]
                missed += not winners.intersection(merged[:cap])
                stats["priority merges"] += 1
            assert missed*len(active) <= 720*(len(active)-cap)
            if len(winners) == 1:
                assert missed*len(active) == 720*(len(active)-cap)
    for m, delta, v in product((10, 25, 40), (1, 3, 5, 8), (2, 6, 9)):
        b = m+delta
        a = m-F(v, delta)
        cutoff = 2*b*b/(3*b-a)
        price = (1-cutoff/b)/(b-a)**2
        risk = F(v, 3*delta**2 + 2*m*delta + v)
        assert price*(v+(m-a)**2) == risk
        assert F(v, delta**2+v)*(1-cutoff/b) == risk
        for k in range(1, 101):
            assert max(0, 1-cutoff/k) <= price*max(k-a, 0)**2
            stats["quadratic majorants"] += 1


def allowances(mean, room):
    """Use variance ≤ mean. Integer cap pays for all occupied ranks through C."""
    v = mean
    shock = v*(1/room-1)
    t = shock/((mean**2+3*shock).sqrt()+mean)
    a = mean-v/t
    b = mean+t
    tangent = 2*b*b/(3*b-a)
    # Solve v <= 4 room (C+1)(C-mean + room(C+1)).
    y = (mean+1+((mean+1)**2+(1+room)*v/room).sqrt())/(2*(1+room))
    return {"Cantelli": int(mean+shock.sqrt()), "priority": int(tangent)+1,
            "excess": int(y)}


def debit(mean, cap, method):
    v = mean
    if method == "Cantelli":
        return v/(v+(cap+1-mean)**2)
    if method == "excess":
        return ((v+(mean-cap)**2).sqrt()+mean-cap)/(2*(cap+1))
    # Tangency at b=mean+t. Bisection in t for this integer cap.
    lo, hi = D(0), D(2)*(mean+cap)
    for _ in range(100):
        t = (lo+hi)/2
        if 2*(mean+t)**2 < cap*(2*mean+3*t+v/t):
            lo = t
        else:
            hi = t
    return v/(3*lo**2+2*mean*lo+v)


def budget(n, count, prep, with_keys):
    slots = n*count
    credit = n*(1-D("1e-6"))*P1_LO-comb(n, 2)*((1+D("1e-6"))*P1_HI)**2
    base = 1-(1-credit)**count-D(".002002")-slots*P1_HI/2**23-D(2)**-59-D(2)**-259
    if with_keys:
        base -= D(comb(slots, 2))/2**128
    fixed = COST+prep*count+D(".0010003")*slots
    return base-D("1e-36"), fixed


def summarize(name, rate, n, count, prep, method):
    keys = method != "Cantelli"
    net, fixed = budget(n, count, prep, keys)
    slots = count*n
    mean = slots*rate
    room = net-D(".50")
    cap = allowances(mean, room)[method]
    risk = debit(mean, cap, method)
    assert risk <= room < debit(mean, cap-1, method)
    calls = count + 2*cap
    print(name, method, prep, count, n, "mean", round(mean, 5), "caps", allowances(mean, room))
    print("slots, input, upper wheel visits", slots, count*SEED+16*slots*keys,
          count*EXTRA_PRIMES if rate == SCREENED else 0)
    print("net pre/post", round(net, 12), round(net-risk, 12), "calls", calls,
          "seconds left, per call, per scan", round(YEAR-fixed, 4),
          round((YEAR-fixed)/calls, 6), round((YEAR-fixed)/slots, 6),
          "years unit", round((fixed+calls)/YEAR, 9))
    return calls


def calendar():
    assert all(524287 % d for d in range(2, isqrt(524287)+1))
    assert D(2)**24*24*(-D(2)*150000**2/221461819).exp() < D(2)**-259
    assert D(2)**24*24*(-D(2)*150000**2/221461838).exp() < D(2)**-259
    assert 221461837//2+150000+5 <= 110880932
    assert 3*256*2**76 < 2**86
    print("raw and screened bounds", RAW, SCREENED, "seed", SEED)
    for name, rate in (("upper", SCREENED), ("raw", RAW)):
        best = {}
        for n in range(32_768, 262145, 8192):
            for count in range(1, min(256, 2**24//n)+1):
                net, _ = budget(n, count, 0, True)
                if net <= D(".50"):
                    continue
                for method, cap in allowances(rate*n*count, net-D(".5")).items():
                    for prep in (4700, 9400):
                        _, fixed = budget(n, count, prep, True)
                        price = (YEAR-fixed)/(count+2*cap)
                        if (prep, method) not in best or best[prep, method][0] < price:
                            best[prep, method] = price, n, count
        for (prep, method), (price, n, count) in sorted(best.items()):
            if method == "excess":
                print(name, "expected excess", prep, n, count, round(price, 5))
                continue
            summarize(name, rate, n, count, prep, method)
        print("same slots net",budget(32768,157,4700,False)[0])


def mask_controls(stats):
    """Compare adaptive replies to the Gram matrix of bits and a literal support."""
    for width in (2, 3, 4):
        size = 1 << width
        for count in (1, 2, 3):
            for sites in combinations(range(size), count):
                gram = [0]*(width+1)
                for i in sites:
                    word = size | i
                    for bit in range(width+1):
                        if word >> bit & 1:
                            gram[bit] ^= word
                patterns = Counter()
                for mask in range(2*size):
                    included = [j for j, i in enumerate(sites) if ((i | size) & mask).bit_count() % 2]
                    patterns[tuple(included)] += 1
                    received = 0
                    for bit in range(width+1):
                        if mask >> bit & 1:
                            received ^= gram[bit]
                    assert received >> width == len(included) % 2
                    if len(included) % 2 and mask % size:
                        pivot = mask & -mask
                        compressed = received & (size-1) & ~pivot
                        if ((size | compressed) & mask).bit_count() % 2 == 0:
                            compressed |= pivot
                        assert compressed == received % size
                        if len(included) == 1:
                            assert compressed == sites[included[0]]
                        else:
                            assert compressed not in sites
                            stats["triple failures"] += 1
                    stats["mask readings"] += 1
                assert len(patterns) == 2**count
                assert set(patterns.values()) == {2*size//2**count}
                stats["support laws"] += 1
    assert stats["triple failures"] > 0
    for modulus, n in ((7, 5), (11, 8), (13, 9), (31, 27)):
        cols = range((n-1).bit_length())
        for left, right in product(range(modulus), repeat=2):
            rank = (left-right) % modulus
            lifted = left if left >= right else left+modulus
            if rank >= n:
                continue
            def active(bit):
                size = 2 << bit
                start = (lifted-size+1) % size
                return (right-start) % size < size//2
            for j, k in product(cols, repeat=2):
                assert (active(j) and active(k)) == bool((rank >> j) & (rank >> k) & 1)
                stats["bit rectangles"] += 1
                if left < right:
                    stats["lost cyclic carry"] += ((left-right) >> j & 1) != (rank >> j & 1)
    assert stats["lost cyclic carry"]


def one_line():
    """One long wrapped line, raw lower wheel and two low-degree replies."""
    prime = next(h for h in range(2**25-1, 2**24, -2)
                 if all(h % k for k in range(3, isqrt(h)+1, 2)))
    assert prime > 2**24
    assert 221_461_813+25 == 221_461_838
    assert 332_192_808*1025+2048*(6_046_254+260-172_461_813) < -156_000*2048
    assert 24*2**24*(-D(2)*150000**2/221461813).exp() < D(2)**-259
    low = P1_LO*(1-D("1e-6"))
    high = P1_HI*(1+D("1e-6"))
    print("one-line repeated prime", prime, "rates", low, high)
    for width in (22, 23, 24):
        minimum, maximum = 2**(width-1)+1, 2**width
        first_count = None
        for count in range(1, 9):
            keep = 1-D(2)**(-count)
            false = P1_HI/2**23

            def net(n, weight=keep, constant=True):
                hit = (3*n*low-n*(n-1)*high**2)/4
                loss = D(count)/2**width if constant else 0
                return weight*hit-loss-D(".002002")-n*false-D(2)**-59-D(2)**-259

            vertex = (3*low+high**2-4*false/keep)/(2*high**2)
            peak = min(maximum, max(minimum, int(vertex+D(".5"))))
            assert all(net(i) <= net(peak) for i in (peak-1, peak+1) if minimum <= i <= maximum)
            if net(peak) < D(".5"):
                if count in (3, 4, 8):
                    print("below", width, count, peak, round(net(peak), 12))
                continue
            left, right = minimum-1, peak
            while right-left > 1:
                mid = (left+right)//2
                if net(mid) >= D(".5"):
                    right = mid
                else:
                    left = mid
            assert net(right) >= D(".5")
            assert right == minimum or net(right-1) < D(".5")
            if first_count is None:
                first_count = count
                for n in sorted({right, peak, maximum}):
                    left_seconds = YEAR-COST-9400-D(".0010003")*n
                    print("two replies", width, count, n, round(net(n), 14),
                          "ideal 3 moments", round(net(n, D(1), False), 12),
                          "left, per bit", round(left_seconds, 4),
                          round(left_seconds/(count+width-1), 5))


if __name__ == "__main__":
    stats = Counter()
    panel(stats)
    priority_controls(stats)
    mask_controls(stats)
    print(dict(stats))
    calendar()
    one_line()
