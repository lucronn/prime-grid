"""Check a random-residue model for the low-period sieve, including its tail."""
from math import gcd, isqrt, prod
from time import process_time

import numpy as np

from grid_aurif_lcm import survivor_mask
from grid_aurif_tower import ROWS, WIDTH, first_columns
from grid_straight_check import LAST, primes_through

CAP = 8267
BEYOND = 160_000_000
WHEEL = (3, 7, 11, 13, 17, 19, 23)
GROUPS = (1, 5, 25, 125, 625)


def sites(periods):
    rows = np.arange(ROWS.start, ROWS.stop, dtype=np.int32)
    starts = np.fromiter(first_columns(), dtype=np.int32)
    mask = survivor_mask()
    g = np.gcd(starts[:, None]+np.arange(WIDTH, dtype=np.int32), 2*rows[:, None]+1)
    occupied = mask != 0
    counts = np.bincount(g[occupied])
    assert tuple(np.nonzero(counts)[0]) == GROUPS
    print("Site counts", counts[list(GROUPS)].tolist())

    measured = []
    first_a = starts.tolist()
    for q, h in periods:
        # U^a V^y=1. For g>1 the primitive combination needs order g.
        u, v = pow(2, 6250, q), pow(5, 3125, q)
        table = {}
        for i in range(WIDTH):
            table.setdefault(pow(u, i, q), []).append(i)
        powers = [pow(u, -j, q) for j in range(h)]
        inverse = pow(v, -11, q)
        step = pow(v, -2, q)
        possible = 0
        for row, start in enumerate(first_a):
            for i in table.get(powers[start%h]*inverse%q, ()):
                if not occupied[row, i]:
                    continue
                group = int(g[row, i])
                if group > 1:
                    y = 2*row+11
                    z = pow(u, (start+i)//group, q)*pow(v, y//group, q) % q
                    if pow(z, group//5, q) == 1:
                        continue
                    assert pow(z, group, q) == 1
                assert h % group == 0
                possible += 1
            inverse = inverse*step % q
        measured.append((q, possible))
    return counts, measured


def weights(counts, groups=GROUPS, cap=CAP):
    phi = list(range(cap+1))
    for p in range(2, cap+1):
        if phi[p] == p:
            for i in range(p, cap+1, p):
                phi[i] -= phi[i]//p
    return [0] + [sum(int(counts[g])*g*phi[g]*phi[h//g]
                      for g in groups if h%g == 0) for h in range(1, cap+1)]


def check_small_groups():
    # Enumerate additive coordinates for the two roots in a cyclic group.
    # For odd k every U is possible. For even k fix its parity by reciprocity.
    tests = 0
    for k in range(1, 51):
        pairs = [(x, y) for x in range(k) for y in range(k)
                 if k%2 or x%2 == (k//2)%2]
        for group in (1, 5, 25):
            counts = [0]*(group+1)
            counts[group] = 1
            formula = weights(counts, (group,), k)
            for a, b in ((0, 1), (1, 1), (2, 7), (3, 5)):
                observed = [0]*(k+1)
                for x, y in pairs:
                    if k//gcd(k, a*x+b*y) == group:
                        observed[k//gcd(k, x, y)] += 1
                for h in range(1, k+1):
                    if k%h == 0:
                        model = formula[h]*multipliers(h)[(k//h)%4]
                        assert observed[h]*k*k == model*len(pairs)
                        tests += 1
    print("Exact small-group comparisons", tests)


def multipliers(h):
    if h % 2:
        return (2, 1, 0, 1)
    if h % 4 == 2:
        return (2, 2, 2, 2)
    return (2, 0, 2, 0)


def compare(low, high, measured, weights):
    first = (low-1)//6250 + 1
    end = (high-1)//6250 + 1
    good = np.ones(end-first, dtype=bool)
    for p in primes_through(isqrt(high)):
        if p not in (2, 5):
            good[(-pow(6250, -1, p)-first)%p::p] = False
    k = np.arange(first, end, dtype=float)
    inverse = good/(k*k)
    # H weights depend on k only through k/h mod 4 after separating 1/k².
    expected = 0.
    for h in range(1, CAP+1):
        for d, factor in enumerate(multipliers(h)):
            if factor:
                part = inverse[(d*h-first) % (4*h)::4*h]
                expected += factor*weights[h]*float(part.sum())
    observed = sum(n for q, n in measured if low < q <= high)
    print("Interval, primes, predicted sites, observed sites", low, high,
          int(good.sum()), round(expected, 2), observed)


def tail(weights):
    # One-sided integer rounding in millionths of a site.
    scale = 10**6
    upper = 0
    for h in range(1, CAP+1):
        limit = (BEYOND-1)//h
        primes = [p for p in WHEEL if h % p]
        numerator = (2 if h%4 == 2 else 1)*prod(p-1 for p in primes)
        denominator = prod(primes)
        error = 4*2**len(primes)
        top = scale*weights[h]*(numerator*limit+error*denominator)
        bottom = h*h*limit*limit*denominator
        upper += (top+bottom-1)//bottom
    print("Model tail upper bound", upper/scale)
    return upper/scale


def evaluate(periods):
    start = process_time()
    check_small_groups()
    counts, measured = sites(periods)
    total = sum(m for q, m in measured)
    assert total == 43_871
    print("Total necessary site incidences", total)
    w = weights(counts)
    for low, high in [(LAST, 10**9), (10**9, 10**10)]:
        compare(low, high, measured, w)
    assert tail(w) < 93
    print("CPU seconds", process_time()-start)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions")
    from grid_aurif_period import scan
    evaluate(scan())
