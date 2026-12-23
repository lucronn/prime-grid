"""Tight mean and whole-list versus stopped pricing for the widest odd step."""

from collections import Counter
from decimal import Decimal as D, ROUND_CEILING, getcontext
from itertools import combinations, product
from math import factorial, gcd, isqrt, pi, prod, sqrt

import numpy as np

getcontext().prec = 65
R = 166_096_404
H = 2*R+1
P_LOW = D(14_288_242_377)/10**17
P_HIGH = D(14_288_242_912)/10**17
PAIR = D("12.000099")
YEAR = D(31_557_600)
PRODUCTS = 110_880_932
PRIMARY = 1+(H-2)*D(".0066899224")+D(".002")*PRODUCTS
REPLAY = PRIMARY+D(".001")*PRODUCTS
FIXED = 75*86400+1+PRIMARY+REPLAY
EPS = D("1e-6")
ROUNDING = D("1e-45")


def mean():
    """Extend the old wheel by a bounded odd-only segmented sieve."""
    limit = 105_250_000
    end = isqrt(limit)
    small = bytearray([1])*(end+1)
    for p in range(2, isqrt(end)+1):
        if small[p]:
            small[p*p::p] = bytes((end-p*p)//p+1)
    divisors = [p for p in range(3, end+1) if small[p]]
    count = first = second = unsigned = 0
    scale = 1 << 62
    for start in range(1 << 25, limit, 1 << 20):
        size = min(limit-start, 1 << 20)//2
        flags = bytearray([1])*size
        for p in divisors:
            offset = (-(start+1)*((p+1)//2)) % p
            flags[offset::p] = bytes((size-1-offset)//p+1)
        primes = 2*np.flatnonzero(np.frombuffer(flags, dtype=np.uint8))+start+1
        count += len(primes)
        terms = scale//primes
        first += int(np.where(primes % 8 < 4, -terms, terms).sum())
        second += int((terms//primes).sum())
        unsigned += int((terms >> 6).sum())
    assert (count, unsigned) == (3_982_565, 4_602_886_202_985_299)
    assert 5**128*2**418 < factorial(128)
    assert R+9860+4-221_461_820 < -55_355_000
    exponent = (D(first)-D(second)/2)/scale
    error = D(3*count)/(2*scale)+D(count)/2**75+ROUNDING
    old_margin = D("1e-29")
    low = (D(".9999847023904")-old_margin)*(exponent-error).exp()-ROUNDING
    high = (D(".9999847024338")+old_margin)*(exponent+error).exp()+ROUNDING
    print("count, unsigned 56, signed 62, second 62", count, unsigned, first, second)
    print("mean bounds", low, high)
    print("35-start total bounds", low*8_650_752, high*8_650_752)
    return high


def local_zero(p):
    return p+(p-1)*(1 if p % 8 in (1, 3) else -1)


def miniature(stats):
    for p in (5, 7, 11, 13, 17, 19):
        count = sum((x*x+8*z*z) % p == 0 for x in range(p) for z in range(p))
        assert count == local_zero(p)
        stats["wrong sign"] += count != 2*p-local_zero(p)
    for factors, dyadic, start, ranks in (((5, 7), 4, 67, 5), ((5, 7, 11), 2, 103, 3),
                                          ((5, 7, 11, 13), 2, 196, 2)):
        wheel = prod(factors)
        step = wheel*(5 if len(factors) < 4 else 1)
        maximum = start+ranks*dyadic*step
        side = isqrt(maximum)+2
        counts = Counter()
        subsets = [prod(group) for order in range(len(factors)+1)
                   for group in combinations(factors, order)]
        for x in range(-side, side+1):
            for z in range(-side, side+1):
                f = 2*x*x+x+9*z*z-2*z
                if start <= f < maximum:
                    counts[f] += 1
        for rank in range(ranks):
            base = start+rank*dyadic*step
            selected = [base+dyadic*u for u in range(step)]
            truth = sum(counts[t] for t in selected if gcd(72*t+17, wheel) == 1)
            sieve = Counter()
            for divisor in subsets:
                chosen = [p for p in factors if divisor % p == 0]
                order = len(chosen)
                classes = prod(local_zero(p) for p in chosen)
                exact = sum(counts[t] for t in selected if (72*t+17) % divisor == 0)
                main = pi*step*classes/(sqrt(18)*divisor**2)
                assert abs(exact-main) < 10*side*classes
                sieve[order] += exact
                stats["CRT bands"] += 1
            current = 0
            for order in range(len(factors)+1):
                current += (-1)**order*sieve[order]
                assert (-1)**order*(current-truth) >= 0
                stats["Bonferroni brackets"] += 1
            assert current == truth
            stats["passing sites"] += truth
            stats["omitted gcd"] += sieve[0]-truth
    assert stats["wrong sign"] and stats["omitted gcd"]


def stop_controls(stats):
    laws = (((1, True), (3, True), (25, False), (0, False)),
            ((11, False), (0, False), (1, True), (29, False)))
    for length in range(1, 6):
        for order in product(range(2), repeat=length):
            total = 0
            for draw in product(range(4), repeat=length):
                for axis, item in zip(order, draw):
                    cost, win = laws[axis][item]
                    total += cost
                    if win:
                        break
            remaining = 4**length
            expected = 0
            for axis in order:
                expected += remaining*sum(cost for cost, _ in laws[axis])//4
                remaining = remaining*sum(not win for _, win in laws[axis])//4
            assert expected == total
            stats["stopped laws"] += 1


def success(n, parity):
    return n*P_LOW*(1-EPS)-PAIR*n*(n-1)*P_HIGH**2/(1 if parity else 2)


def prices(sites, slots, starts, fail, reached):
    net = 1-fail-D(".002002")-slots*P_HIGH/2**23-D(2)**-59-D(2)**-259-ROUNDING
    room = net-D(".50")
    if room <= 0:
        return None
    cost = FIXED+4700*starts+D(".0010003")*slots
    full = int((slots*sites/room).to_integral_value(rounding=ROUND_CEILING))
    stop = int(((reached*sites+ROUNDING)/room).to_integral_value(rounding=ROUND_CEILING))
    assert stop <= full and cost < YEAR
    assert net-reached*sites/stop >= D(".50")
    return dict(net=net, expected_stop=reached*sites, full=full, stop=stop,
                fixed_seconds=cost, full_rate=(YEAR-cost)/full,
                stop_rate=(YEAR-cost)/stop, saving=100*(full-stop)/(cost+full),
                speedup=(cost+full)/(cost+stop), full_years=(cost+full)/YEAR,
                stopped_years=(cost+stop)/YEAR, direct_break_even=(YEAR*138222-cost)/stop)


def report(name, result):
    print(name, {key: round(float(value), 10) if isinstance(value, D) else value
                 for key, value in result.items()})


def calendar(sites):
    original = [262144]*32+[131072, 65536, 65536]
    for parity in (True, False):
        for order in (original, original[::-1]):
            fail, reached = D(1), D(0)
            for n in order:
                reached += n*fail
                fail *= 1-success(n, parity)
            result = prices(sites, sum(order), len(order), fail, reached)
            report(("parity" if parity else "any", order[0]), result)
    best = {}
    for n in range(32768, 262145, 8192):
        hit = success(n, False)
        fail, reached = D(1), D(0)
        for groups in range(1, min(256, 2**24//n)+1):
            reached += n*fail
            fail *= 1-hit
            result = prices(sites, n*groups, groups, fail, reached)
            if result:
                for key in ("full_rate", "stop_rate"):
                    if key not in best or result[key] > best[key][0]:
                        best[key] = (result[key], n, groups, result)
    for name, (_, n, groups, result) in best.items():
        report((name, n, groups, n*groups, groups*27_682_739), result)


if __name__ == "__main__":
    stats = Counter()
    miniature(stats)
    stop_controls(stats)
    print(dict(stats))
    calendar(mean())
