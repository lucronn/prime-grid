"""Robust one-proof schedules for the five-condition intersection."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement

from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryoccupied import maximum, power_bound

SCALE = 128*10**36
PARTS = 128
READ = F(2, 1000)
PLANS = ((1024, F(".00010137560"), F(".000170438"), (14132, 12029, 11599)),
         (16384, F(".00150227835"), F(".002727002"), (1251, 1035, 972)))


def values(x, n):
    """Lower and upper values of g, h and -h', and an upper for h''."""
    base = (1-x)*SCALE
    assert base.denominator == 1
    lo, hi = [F(power_bound(base.numerator, n, SCALE, up), SCALE) for up in (False, True)]
    g, top = 1-hi, 1-lo
    h, upper = g/x, top/x
    slope_low = (h-n*hi/(1-x))/x
    slope_high = (upper-n*lo/(1-x))/x
    second = (2*slope_high-n*(n-1)*lo/(1-x)**2)/x
    assert 0 < slope_low < slope_high and second > 0
    return g, top, h, upper, slope_low, slope_high, second


def enclosures(l, m, n):
    """Use the chord of g and the left tangent of each convex term."""
    c = l-m/2
    step = (m-l)/PARTS
    a = l
    left = values(a, n)
    lower = [F(1)]*4
    for _ in range(PARTS):
        right = values(a+step, n)
        other = values(2*a-m, n)
        g, _, h, _, j, j_upper, second = left
        for d, base in ((0, g), (step, right[0])):
            h_line = h-d*j_upper
            b_line = h+(m-a)*j-d*(2*j_upper+(m-a)*second)
            end = other[2]-2*d*other[5]
            bounds = (base/2+c*h_line,
                      base/6+(l-m/6)*h_line,
                      base/2+c*b_line,
                      base/2+c*end)
            lower = [min(v, w) for v, w in zip(lower, bounds)]
        a += step
        left = right
    assert a == m
    first, common, two, full = lower
    return first, min(common, two), min(common, full)


def upper_at_l(l, m, n):
    """Attaining law for the relaxed two-moment information at p=l."""
    c = l-m/2
    _, g, _, h, _, j, _ = values(l, n)
    first = g/2+c*h
    return first, first+c*(m-l)*j, g/2+c*values(2*l-m, n)[3]


def schedules():
    for width, l, m, draws in PLANS:
        max_slots = maximum(width)
        assert l < m < 2*l and max_slots == (1396 if width == 1024 else 22298)
        for policy, n in enumerate(draws):
            risk = F(n, 2**95)+F(max_slots, 2**128)
            floor = enclosures(l, m, n)[policy]-READ-risk
            previous = upper_at_l(l, m, n-1)[policy]-READ
            assert previous < F(1, 2) <= floor
            input_bits = n*(2*166490646-111490646-(width.bit_length()-1)-3+128)
            coins = (max_slots-1)*((max_slots-1).bit_length()+128)
            expected = values(l, n)[3]
            if policy == 1:
                expected += (m-l)*values(l, n)[5]
            elif policy == 2:
                expected = values(2*l-m, n)[3]
            print("Width, policy, n, floor and previous (outward 1e-10)", width, policy, n,
                  int(floor*10**10), -int(-previous*10**10//1))
            print("Expected starts upper, slots, CRT digits, start and shuffle bits",
                  -(-expected//1), n*max_slots, n*142543, input_bits, coins)
            print("Seconds per grid and per slot", *(round(s/n, 3) for s in (15612801, 17612443)),
                  *(round(s/(n*max_slots), 6) for s in (15612801, 17612443)))


def exact_functions(p, l, m, n):
    def g(x):
        return 1-(1-x)**n
    def h(x):
        return g(x)/x
    c = l-m/2
    j = (h(p)-n*(1-p)**(n-1))/p
    first = g(p)/2+c*h(p)
    extra = g(p)/6+(l-m/6)*h(p)
    two = first+c*(m-p)*j
    full = g(p)/2+c*h(2*p-m)
    return first, extra, two, full


def state_check(law, n, mode):
    """Integer state masses, using 12 equally likely choices per occupied list."""
    step = 12*sum(law.values())
    pending = 1
    holding = held_prime = won = 0
    for _ in range(n):
        continuing = fallback = good_fallback = 0
        success = step*won
        for (s, z), count in law.items():
            mass = count*12
            if s == 0:
                continuing += mass*pending
                fallback += mass*holding
                good_fallback += mass*held_prime
            elif s == 1 or mode == 0:
                success += (pending+holding)*mass*z//s
            else:
                fallback += pending*mass
                good_fallback += pending*mass*z//s
                if mode == 1:
                    success += held_prime*mass
                else:
                    fallback += holding*mass
                    good_fallback += held_prime*mass
        pending, holding, held_prime, won = continuing, fallback, good_fallback, success
    return F(won+held_prime, step**n)


def small_laws():
    points = ((0, 0), (1, 0), (1, 1), (2, 1), (2, 2), (3, 0), (4, 1))
    totals = Counter()
    for sample in combinations_with_replacement(points, 11):
        law = Counter(sample)
        l = F(sum(z > 0 for s, z in sample), 11)
        m = F(sum(s for s, z in sample), 11)
        p = F(11-law[(0, 0)], 11)
        if not l <= m < min(2*l, 1):
            continue
        for n in (1, 3, 6, 10):
            first, common, two, full = exact_functions(p, l, m, n)
            real = [state_check(law, n, mode) for mode in range(3)]
            assert first <= real[0]
            totals["strict reversal"] += real[1] < real[0]
            assert min(common, two) <= real[1] and min(common, full) <= real[2]
            if set(law) <= set(points[:4]):
                assert real == [first, two, full]
                totals["extremal"] += 1
            totals["laws and sizes"] += 1
            totals["multiple primes"] += (2, 2) in law
            totals["long lists"] += any(s > 2 for s, z in law)
            totals["two better"] += real[1] > real[0]
            totals["full better"] += real[2] > real[1]
    assert len(totals) == 7 and min(totals.values()) > 0
    l, m = F(1, 10), F(14, 100)
    center = min(exact_functions(F(i, 1000), l, m, 10)[3] for i in range(101, 140))
    assert center < min(exact_functions(x, l, m, 10)[3] for x in (l, m))
    print("Finite checks", dict(totals), "interior control", float(center))


if __name__ == "__main__":
    small_laws()
    schedules()
