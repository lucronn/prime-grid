"""Certified branch-odds limits for sequential masked diffusion with an oracle."""

from fractions import Fraction
from functools import cache
from math import comb
from time import process_time

from flint import arb, ctx


N = 16_670_209
DEPTH = 26
DRAWS = 12
HMAX = 10
# Entries for h=1,...,10. These choices need not be optimal for validity.
SHIFTS = (0, 4, 8, 12, 14, 16, 18, 20, 22, 24)
SHARES = (12, 18, 22, 25, 28, 30, 32, 34, 36)


def tangent(g, theta, a, b):
    """Upper bound on the best binary split by a supporting line."""
    # Bisection only selects the contact point. The certificate uses balls below.
    gain, exponent, left, right = map(float, (g, theta, a, b))
    lo, hi = 0., 1.
    for _ in range(46):
        t = (lo+hi)/2
        u = gain*left*t**(-exponent)
        v = right*(1-t)**(-exponent)
        slope = (1-exponent)*(u-v)
        if slope*(1+(gain-1)*t) > (gain-1)*(t*u+(1-t)*v):
            lo = t
        else:
            hi = t
    x = arb(t)
    u = g*a*x**(-theta)
    v = b*(1-x)**(-theta)
    value = x*u+(1-x)*v
    slope = (1-theta)*(u-v)
    return (value-x*slope).max((value+(1-x)*slope)/g)


def envelope(g, theta, h):
    """Return D and C_h with P(k,h,n) <= C_h * D^k / n^theta."""
    assert 1/g < theta < 1
    ratio = (1-theta)/((g-1)*theta)
    D = g*theta*ratio**(1-theta)
    coeff = [arb(0), arb(1)]
    for size in range(2, h+1):
        best = arb(0)
        for a in range(1, size):
            bound = tangent(g, theta, coeff[a], coeff[size-a])
            best = best.max(bound/D)
        coeff.append(best)
    return D, coeff[h]


def policy(n, k, h, g):
    """An attainable probability by subdividing the actual eligible words freely."""
    assert h <= n <= 1 << k
    if h == 0:
        return 0
    if n == h:
        return 1
    # A single winner follows approximately equal successive size ratios.
    if h == 1:
        wanted = round(n**(1-1/k))
    else:
        wanted = round(n*SHARES[h-2]/100)
    a = max(1, h-1)
    b = h-a
    cap = 1 << (k-1)
    left = min(cap, n-max(1, b), max(wanted, a, n-cap))
    assert a <= left <= cap and max(1, b) <= n-left <= cap
    high = policy(left, k-1, a, g)
    low = policy(n-left, k-1, b, g)
    return (g*left*high+(n-left)*low)/(g*left+n-left)


@cache
def optimum(n, k, h, g):
    """Exact exhaustive optimization over all ordered binary partitions."""
    if h == 0 or n == h:
        return Fraction(h, n)
    cap = 1 << (k-1)
    best = Fraction(0)
    for a in range(h+1):
        for x in range(max(1, a, n-cap), min(n-1, n-h+a, cap)+1):
            left = optimum(x, k-1, a, g)
            right = optimum(n-x, k-1, h-a, g)
            best = max(best, (g*x*left+(n-x)*right)/(g*x+n-x))
    return best


def controls():
    checks = 0
    for g in (Fraction(31, 4), Fraction(8)):
        for h in range(1, 6):
            D, c = envelope(arb(g.numerator)/g.denominator, arb(1)/4, h)
            for k in range(1, 6):
                for n in range(h, (1 << k)+1):
                    exact = optimum(n, k, h, g)
                    assert arb(exact.numerator)/exact.denominator < c*D**k/arb(n)**(arb(1)/4)
                    if h <= 2:
                        assert policy(n, k, h, g) <= exact
                    checks += 1
    print("Exhaustive small bounds", checks)


def conditional(g, h):
    theta = 1/(1+(g-1)*arb(N-DRAWS+1)**(-arb(1)/DEPTH))-arb(SHIFTS[h-1])/1000
    D, coeff = envelope(g, theta, h)
    miss_policy = miss_best = arb(1)
    for n in range(N, N-DRAWS, -1):
        achievable = policy(n, DEPTH, h, g)
        upper = coeff*D**DEPTH/arb(n)**theta
        assert 0 < achievable < upper < 1
        miss_policy *= 1-achievable
        miss_best *= 1-upper
    return 1-miss_policy, 1-miss_best


def average(bounds, mean):
    p = mean/N
    lower = upper = arb(0)
    tail = 1-(1-p)**N
    for h, (low, high) in enumerate(bounds, 1):
        weight = comb(N, h)*p**h*(1-p)**(N-h)
        lower += low*weight
        upper += high*weight
        tail -= weight
    assert 0 < tail < arb(1)/10000
    return lower, upper+tail, tail


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    controls()
    checked = process_time()
    for g in (arb("7.75"), arb("7.8"), arb(8)):
        bounds = [conditional(g, h) for h in range(1, HMAX+1)]
        for mean in (arb("1.5"), arb("1.78825"), arb("2.2")):
            low, high, tail = average(bounds, mean)
            print("Odds, mean, attainable, upper, tail", *map(float, (g, mean, low, high, tail)))
            if abs(mean-arb("1.78825")) < arb("0.000001"):
                if g < arb("7.76"):
                    assert high < arb("0.4995")
                else:
                    assert low > arb("0.5025")
    print("Control and target CPU", checked-start, process_time()-checked)
