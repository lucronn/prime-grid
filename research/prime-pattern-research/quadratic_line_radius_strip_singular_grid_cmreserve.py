"""Measured terminal omissions and local wheel charges on small complete groups."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations
from math import gcd, isqrt, log, prod

from flint import fmpz

from quadratic_line_radius_strip_singular_grid_cmfour import local_count, local_wheel
from structure import primes_through

LAG = 3
D = 5
PRIMES = [p for p in primes_through(1 << 12) if p % 8 in (1, 7)]
WHEEL = prod(PRIMES)
P = prod(1-2/p for p in PRIMES)


@cache
def joint(gap, offsets):
    delta = 1 << (2*gap+7)
    assert offsets[-1]**2 < delta
    small = prod(local_count(offsets, p, jump)/p for p, jump in local_wheel(gap))
    rest = prod(1-2*len(offsets)/p for p in PRIMES if p > delta)
    result = small*rest
    assert abs(result-P**len(offsets)) > 1e-10
    return result


@cache
def wheel_bound(gap, slots):
    if len(slots) <= 4:
        return 0.
    bounds = [P*(len(slots)-4)]
    for order, denominator in ((2, 7), (3, 10)):
        total = 0.
        for indices in combinations(slots, order):
            total += joint(gap, tuple(i-indices[0] for i in indices))
        bounds.append(total/denominator)
    return min(bounds)


def census(k):
    center = 1 << (2*k+3)
    radius = isqrt(center-1)
    stride = 1 << (k-LAG-1)
    u0 = next(u for u in range(5) if (1+((9+18*u) << (D-1))) % 5 == 0)
    assert (90*255 << (D-1)) < stride
    by_gap = [Counter() for _ in range(3)]
    totals = Counter()
    for seed in range(256):
        w = 1+((9+18*(u0+5*seed)) << (D-1))
        assert w % 5 == 0
        lo, hi = -((radius+w)//stride), (radius-w)//stride
        row = {}
        for j in range(lo, hi+1):
            x = w+j*stride
            label = center-x*x
            assert x % 8 == 1 and label > PRIMES[-1]
            if label % 5 not in (2, 3):
                continue
            prime = bool(fmpz(label).is_prime())
            survives = gcd(label, WHEEL) == 1
            assert not prime or survives
            row[j] = prime, survives, 3.7003/log(label)
            totals["slots"] += 1
            totals["survivors"] += survives
            totals["primes"] += prime
            totals["predicted"] += row[j][2]
        upper = 1.05*max(rate for _, _, rate in row.values())/P
        for gap, stats in enumerate(by_gap):
            width = 1 << (LAG-gap)
            bins = defaultdict(list)
            for j in row:
                bins[j % width].append(j)
            for indices in bins.values():
                slots = tuple((j-indices[0])//width for j in indices)
                stats["bound"] += upper*wheel_bound(gap, slots)
                alive = [j for j in indices if row[j][1]]
                stats["bins"] += 1
                if len(alive) <= 4:
                    continue
                fraction = 1-4/len(alive)
                stats["over"] += 1
                stats["omitted"] += fraction*sum(row[j][0] for j in alive)
                stats["plug-in"] += fraction*1.05*sum(row[j][2] for j in alive)/P
    print("K", k, dict(totals))
    for gap, stats in enumerate(by_gap):
        print(gap, {key: round(value, 5) for key, value in stats.items()})
    return totals, by_gap


if __name__ == "__main__":
    print("Active primes, density", len(PRIMES), P)
    for window in ((23, 24), (27, 29, 30)):
        rows = [census(k) for k in window]
        print("Window totals", dict(sum((row[0] for row in rows), Counter())))
        for gap in range(3):
            stats = sum((row[1][gap] for row in rows), Counter())
            print("Gap, observed / charge, observed / plug-in", gap,
                  round(stats["omitted"]/stats["bound"], 6),
                  round(stats["omitted"]/stats["plug-in"], 6))
    print("Distinct offset sets", joint.cache_info().misses)
