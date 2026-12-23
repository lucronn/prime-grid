"""Statistical bounds for a portion of the third band on the original cubic."""

from math import comb

from flint import arb, ctx

from prime_norm_window_sampler_afterhit import WINDOW, inherited, path_tail
from prime_norm_window_sampler_cubic import pi
from prime_norm_window_sampler_forecast import (
    EARLY, N, PIVOT, SEGMENTS, START_BITS, TOP, WIDTH, moments,
)
from prime_norm_window_sampler_occupancy import V_MIN, V_MAX, interval
from prime_norm_window_sampler_thin import shifts


def intervals():
    """Same quotient moments and quartic remainder as the forecast, in ascending order."""
    table = moments(TOP)
    two = arb(2)
    initial = log_low = log_high = arb(0)
    for k in range(4095, 0, -1):
        lo, hi = TOP//(k+1), TOP//k
        n, s1, s2, s3 = [u-v for u, v in zip(table[hi], table[lo], strict=True)]
        if not n:
            continue
        low, high = arb(TOP)/(k+1), arb(TOP)/k
        h, a = 2*k+1, arb(2*k*(k+1))/TOP
        total = (32*h**3-16*h)*a*n+(8-48*h*h)*a**2*s1+32*h*a**3*s2-8*a**4*s3
        norm = 8*h**4-8*h**2+1
        lower, upper = total/(norm+1), total/(norm-1)
        assert lower > 0
        bound = upper*(1+1/(low-1))
        theta = n*(arb(s1)/n).log()/two.log()
        if k >= 256:
            initial += theta
        else:
            yield n, low, high, lower, upper, theta, (-log_low).exp(), (-log_high-bound).exp(), bound
        log_low += lower
        log_high += bound
    assert initial < EARLY
    assert log_high < arb(".5")
    print("wheel survival through 32", float((-log_high).exp()), float((-log_low).exp()))
    assert (-log_high).exp() > arb(".62499")
    assert (-log_low).exp() < arb(".62515")


def diagonal(low, movement):
    """Orders 2..5 of the clipped segment generating-function bound."""
    x, y, z = [SEGMENTS*(comb(WIDTH, j)*((1+arb(2)**-100)/low)**j+3*movement)
               for j in range(1, 4)]
    b2 = y+x*x/2
    b3 = z+x*y+x**3/6
    b4 = x*z+y*y/2+x*x*y/2+x**4/24
    b5 = y*z+x*x*z/2+x*y*y/2+x**3*y/6+x**5/120
    return (2*b2+3*b3)/2, (3*b3+12*b4+10*b5)/3


def forecast(movement):
    two = arb(2)
    ln2 = two.log()
    mean = arb(EARLY)
    pair = triple = weight = diag2 = diag3 = missed = variance = arb(0)
    critical = (1-1/two.sqrt())/2
    for n, low, high, lower, upper, theta, left, right, bound in intervals():
        # Oppositely ordered weights, then concavity of log at the harmonic mean.
        t = high.log()/ln2
        log_mean = (n/lower).log()/ln2
        single = N*left*(1-(-bound).exp())*log_mean
        pair_floor = comb(WIDTH, 2)*SEGMENTS**2*right**2*lower**2*log_mean/n
        a, b = 1/high, 1/low
        second = (a+b)*upper-n*a*b
        third = (a*a+a*b+b*b)*upper-n*a*b*(a+b)
        triple_cap = N**3*left**3*t*third/6
        active = single-pair_floor+triple_cap
        pivot = active/theta
        slope = 3-4*pivot
        assert pivot > 0 and slope > 0
        mean += slope*active+2*pivot**2*theta
        pair += slope*comb(N, 2)*left**2*t*second
        triple += slope*triple_cap
        weight += upper*t*slope
        d2, d3 = diagonal(low, movement)
        diag2 += upper*(t*slope)**2*N*d2
        diag3 += upper*(t*slope)**2*N*d3
        r = min(critical, N/low)
        variance += n*t**2*r*(1-r)*(1-2*r)**2
        missed += upper*t**2*N
    assert (arb("1.001")*arb("1.5")).exp() < 1+arb("2.33")*arb("1.5")
    sd = weight/2*(N*(1+movement)/(1-movement)).sqrt()+two**-100
    for r, cap, diag in ((2, pair, diag2), (3, triple, diag3)):
        collisions = r*r*(arb(".5")/N+(two**-20+movement)/WIDTH)
        inflation = (1+4/arb(PIVOT))*(1+arb("2.33")*collisions)
        clip = r/(PIVOT*arb(".624")**r)
        mean += clip*cap+two**-100
        sd += ((inflation-1+2*clip)*cap**2+diag+two**-100).sqrt()
    repeat = 1+2*TOP*movement/((SEGMENTS-1)*(1-movement))+two**-100
    mixed = 3*repeat*triple/(WIDTH*arb(".624")**3)
    assert mean < 215_975_815 and sd < 61_900 and mixed < 585
    assert missed < 2_845_000_000 and variance < 2_224_000_000
    print("mean, SD, repeated triples, missed variance, martingale variance",
          *map(float, (mean, sd, mixed, missed, variance)))


def ceiling(charge, miss_cost, jump, extra, level, reserve, penalty):
    two = arb(2)
    stop = START_BITS-WINDOW-2*(extra+level)-2000
    slack = stop-215_975_815-charge-reserve-penalty
    assert slack > 0
    risk = arb(61900)**2/(arb(61900)**2+slack**2)+arb(585)/penalty
    transfer = (1+two**-450)*(1+(arb(2_845_000_000)+miss_cost)/extra**2)
    tail = path_tail(2_224_000_000+jump*charge, jump, reserve)
    prime = 2/(arb(".0202")*level*two.log())
    return inherited()[1]+risk+transfer*(tail+prime)


def extension():
    two = arb(2)
    gamma = (-arb.const_euler()).exp()
    ln2 = two.log()
    early_low = arb(V_MIN)*arb(".62499")
    early_high = arb(V_MAX)*arb(".62515")
    ratio_upper = gamma/(32*ln2*early_low*(1-1/(2*(32*ln2)**2)))
    ratio_lower = gamma/(32*ln2*early_high*(1+1/(2*(40*ln2)**2)))
    assert gamma/(40*ln2*(1+1/(2*(40*ln2)**2))) > arb(".0202")
    raw = 2+1/(1-120000/two**32)
    first = raw*(32-32*ratio_lower+32*ratio_upper*(arb(40)/32).log())
    repeated = raw*arb("8.11")
    print("first and complete charge per slot", float(first), float(repeated))
    for n, rate, settings, limit in (
        (88_000, first, (55000, 50000, 190000, 105000), ".025818"),
        (100_000, first, (45000, 35000, 180000, 60000), ".049364"),
        (120_000, first, (30000, 10000, 140000, 10000), ".429665"),
        (106_000, repeated, (30000, 10000, 140000, 10000), ".416357"),
    ):
        bound = ceiling(n*rate, n*40*arb("8.11"), 57, *settings)
        print("slots, two-choice ceiling", n, float(bound))
        assert bound < arb(limit)

    maximum = 7_900_000
    limit = 14_500_000
    endpoint = TOP+19*2**24
    actual = pi(endpoint)-203_280_221
    assert actual < limit
    variance = N*arb(".251")
    assert interval(32)[1] < arb(".62568")
    overflow = variance/(variance+(maximum-N*arb(".62568"))**2)
    charge = 3*maximum*limit*32/two**32
    bound = overflow+ceiling(charge, 40*charge/3, 40, 30000, 10000, 150000, 15000)
    print("all survivors, endpoint, extra primes, overflow, two-choice ceiling",
          endpoint, actual, float(overflow), float(bound))
    assert bound < arb(".356034")


def controls():
    """Compare the two slice inequalities to direct weighted finite sums."""
    primes = (17, 19, 23, 29, 31, 37, 41, 43, 47, 53)
    checks = 0
    for mask in range(1, 1 << len(primes)):
        n = mask.bit_count()
        if n < 2:
            continue
        live = arb(1)
        first = second = reciprocal = arb(0)
        for i, p in enumerate(primes):
            if mask >> i & 1:
                first += live*arb(p).log()/p
                second += live**2*arb(p).log()/p**2
                reciprocal += arb(1)/p
                live *= 1-arb(1)/p
        harmonic = n/reciprocal
        assert first < (1-live)*harmonic.log()
        assert second > live**2*reciprocal**2*harmonic.log()/n
        checks += 1
    print("toy weighted interval checks", checks)


if __name__ == "__main__":
    with ctx.workprec(160):
        controls()
        forecast(shifts()[0])
        extension()
