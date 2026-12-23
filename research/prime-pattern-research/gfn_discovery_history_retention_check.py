"""Replay DESIGN rows from gfn_discovery_history_retention.py on standard input."""

from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from functools import cache
from itertools import combinations, combinations_with_replacement, islice
from math import comb, prod
import sys

import gfn_discovery_history_support_price as price


JOBS = {1: 1_564_700, 5: 1_500_163, 10: 1_419_491}
POWER = D(".8")
SIZE = D(".025")


@cache
def failure(group, take):
    # Entries are individual success probabilities in eighths.
    total = sum(prod(8-x for x in subset) for subset in combinations(group, take))
    return F(total, comb(len(group), take)*8**take)


def check_prefixes():
    cases = 0
    for count in range(1, 8):
        for f in (F(1, 3), F(1, 2), F(4, 5), F(9, 10)):
            high = int(f*count)
            for first in combinations_with_replacement((0, 1, 4, 7), high):
                for rest in combinations_with_replacement((0, 1, 4, 7), count-high):
                    total = sum(first)+sum(rest)
                    if total < 2*count:
                        continue
                    share = F(sum(first), total) if high else f
                    if share < f:
                        continue
                    slope = (share-f)/(1-f)
                    for k in range(1 if high else count, count+2):
                        draws = min(count, k)
                        miss = failure(first, min(k, high))*failure(rest, max(0, draws-high))
                        units = (1-slope)*draws+slope*min(count, k/f)
                        assert miss <= (1-units/(4*draws))**draws
                        cases += 1
    print("Exact heterogeneous prefixes", cases)


def bound(k, f, share, hazard, mean, fourth):
    # Weighted capped counts instead of three intersecting lines.
    spread = fourth.sqrt().sqrt()

    def excess(x):
        if x > spread:
            return 27*fourth/(256*x**3)
        return (128*(spread-x)+27*x)/256

    slope = (share-f)/(1-f)
    anchor = (1-slope)*k+slope*min(mean, k/f)
    loss = (1-slope)*excess(mean-k)+slope*excess(abs(mean-k/f))
    variance = ((anchor-k)*spread/(mean-k))**2
    return max(0, 1-(-hazard*anchor).exp()-hazard*(loss+hazard*variance/2))


def check_pools():
    cases = 0
    for pool in ((0, 0, 0, 56), (2, 12, 15, 16, 40), (17, 18, 19), (20,)*3, (21, 22)):
        actual = D(sum(pool))/len(pool)
        fourth = sum((c-actual)**4 for c in pool)/len(pool)
        for mean in (actual, actual*D(".9")):
            for f in map(D, (".25", ".6", ".8", ".95")):
                for share in (f, (1+f)/2, D(1)):
                    for p in (D(".000001"), D(".0625")):
                        hazard = -(1-p).ln()
                        for k in range(4, int(mean)):
                            success = D(0)
                            for c in pool:
                                high = int(c*f)
                                top = c*p*share/high if high else p
                                low = c*p*(1-share)/(c-high) if high else p
                                assert 0 <= top <= 1 and 0 <= low <= 1
                                miss = (1-top)**min(k, high)*(1-low)**max(0, min(k, c)-high)
                                success += 1-miss
                            assert bound(k, f, share, hazard, mean, fourth) <= success/len(pool)+D("1e-65")
                            cases += 1
    print("Discrete random pools and prefixes", cases)


def tail(n, c, p):
    """Binomial sum from the all-hit outcome down to c, without a beta CDF."""
    assert 1 <= c <= n and 0 < p <= 1
    return sum(term for _, term in islice(masses(n, p), n-c+1))


def inverse(n, c, level):
    lo, hi = D(0), D(1)
    for _ in range(70):
        mid = (lo+hi)/2
        if tail(n, c, mid) < level:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


def check_cutoffs(margin):
    tested = possible = 0
    sides = set()
    envelopes = (("1.1", "0"), ("1.2", ".25"), ("1.3", ".25"), ("1.5", ".1"), ("2", "0"))
    for n in (1, 2, 3, 5, 8, 13, 21, 34, 55):
        roots = [(inverse(n, c, POWER), inverse(n, c, SIZE)) for c in range(1, n+1)]
        for lift, floor in envelopes:
            high, low = D(lift), D(floor)
            peak = high*(1-low)/(high-low)
            split = sum(r <= peak for r, _ in roots)
            for saving in JOBS:
                feasible = []
                for c, (r, q) in enumerate(roots, 1):
                    # At this cutoff use the least f with power .8, and the
                    # largest null share at size .025, both by direct inversion.
                    f = r/high if r <= peak else 1-(1-r)/low
                    if q > f:
                        residual = margin(saving, f, q)
                        assert abs(residual) > D("1e-16")
                        if residual > 0:
                            feasible.append(c)
                    tested += 1
                if feasible:
                    sides.add((split in feasible, split+1 in feasible))
                    possible += 1
    assert sides == {(True, False), (False, True), (True, True)}
    print("All small cutoffs, feasible designs", tested, possible)


def masses(n, p):
    term = p**n
    for c in range(n, -1, -1):
        yield c, term
        term *= c*(1-p)/((n-c+1)*p)


def powers(n, q, r):
    """Accumulate both tails until the next mass would exceed the size limit."""
    size = power = D(0)
    for (_, a), (_, b) in zip(masses(n, q), masses(n, r), strict=True):
        if size+a >= SIZE:
            return power, power+b*(SIZE-size)/a
        size += a
        power += b
    raise AssertionError("No size crossing")


def check_minimum(margin, saving, lift, floor, fixed, first, n):
    peak = D(".8") if fixed else (1-floor)/(lift-floor)
    r = min(peak*lift, 1-floor*(1-peak))
    lo, hi = peak, r
    for _ in range(60):
        mid = (lo+hi)/2
        if margin(saving, peak, mid) < 0:
            lo = mid
        else:
            hi = mid
    assert first <= n and margin(saving, peak, lo) < 0 <= margin(saving, peak, hi)
    assert powers(first-1, lo, r)[1] < POWER <= powers(first, hi, r)[1]
    for m in range(first, n):
        if fixed:
            assert powers(m, lo, r)[0] < POWER
            continue
        total = D(0)
        for split, term in masses(m, r):
            total += term
            if total >= POWER:
                break
        for c in (split, split+1):
            if 1 <= c <= m:
                needed = inverse(m, c, POWER)
                fraction = needed/lift if needed <= r else 1-(1-needed)/floor
                null = inverse(m, c, SIZE)
                assert null <= fraction or margin(saving, fraction, null) < -D("1e-16")


def replay(lines, margin):
    count = excluded = 0
    for line in lines:
        if line.startswith("INFEASIBLE "):
            _, saving, lift, floor, policy, anchor, r = line.split()
            lift, floor, anchor, r = map(D, (lift, floor, anchor, r))
            peak = D(".8") if policy == "fixed" else (1-floor)/(lift-floor)
            assert abs(anchor-peak) < D("1e-50")
            assert abs(r-min(peak*lift, 1-floor*(1-peak))) < D("1e-50")
            assert margin(int(saving), anchor, r) < 0
            excluded += 1
            continue
        if not line.startswith("DESIGN "):
            continue
        _, saving, lift, floor, policy, n, c, f, lo, hi, r, first = line.split()
        saving, n, c = int(saving), int(n), int(c)
        lift, floor, f, lo, hi, r = map(D, (lift, floor, f, lo, hi, r))
        assert policy in ("fixed", "free") and (policy == "free" or f == D(".8"))
        assert 0 < f <= lo < hi < r <= 1
        assert f*min(k for k, _ in price.weights(JOBS[saving])) >= 1
        expected = min(lift*f, 1-floor*(1-f))
        assert abs(expected-r) < D("1e-50")
        assert margin(saving, f, lo) < 0 <= margin(saving, f, hi)
        assert tail(n, c, hi) < SIZE and tail(n, c, expected) >= POWER
        check_minimum(margin, saving, lift, floor, policy == "fixed", int(first), n)
        count += 1
    assert count+excluded == 32, "Pass the complete design report on stdin"
    print("Verified minima, score brackets, size and power, infeasible cases", count, excluded)


def check(lines):
    hazard, target, debit = price.reference()
    mean = D(12*price.RANK//25)
    fourth = D(price.blocks.MOMENT.numerator)/price.blocks.MOMENT.denominator
    ends = price.tariff()
    for saving, n in JOBS.items():
        cap = price.REFERENCE*F(100-saving, 100)
        assert price.costs(n, ends)[1] <= cap < price.costs(n+1, ends)[1]

    def margin(saving, f, share):
        weights = price.weights(JOBS[saving])
        value = sum(w*bound(k, f, share, hazard, mean, fourth) for k, w in weights)
        return value-(target+debit)

    check_prefixes()
    check_pools()
    check_cutoffs(margin)
    replay(lines, margin)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Checks require assertions")
    price.ctx.prec = 192
    with localcontext() as arithmetic:
        arithmetic.prec = 72
        check(sys.stdin)
