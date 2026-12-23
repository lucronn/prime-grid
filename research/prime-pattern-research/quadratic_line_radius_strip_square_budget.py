"""Rational GRH budget for a fixed square step and its random multiples."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import factorial, prod

from cf_sieve import prime_quotients
from quadratic_line_radius_strip_cubic_proof import log_bounds
from quadratic_line_radius_strip_stride import rectangle
from quadratic_line_radius_strip_ternary_line import SLOTS, SQUARE, median, positive, trial
from quadratic_line_radius_strip_third import clear_gap, sum_trace


A = 69_863_443
HEIGHT = 172_105_339
START_BITS = 175_000_128
STRIDE_BITS = 166_096_600
LEVEL = 86_000_000
EPS = F(1, 2**120)
DEBIT = F(1, 10**7)+F(1, 2**104)
LO, HI = F("1.0774"), F("1.0820")
RATIO = F(332_192_810, 332_192_809)
SIEVE_RATIO = F(332_192_811, LEVEL)


def constants():
    low2, high2 = log_bounds(F(2))
    low3, high3 = log_bounds(F(3))
    assert 332_192_810 < (3*A-1)*low3/high2 < (3*A-1)*high3/low2 < 332_192_811
    assert 110_730_938 < (A+1)*low3/high2 < (A+1)*high3/low2 < 110_730_940
    counts, _ = prime_quotients(24)
    upper = sum(j*(counts[2**j]-counts[2**(j-1)]) for j in range(3, 25))
    lower = upper-(counts[2**24]-2)
    assert (lower, upper) == (23_600_394, 24_678_263)
    mlo = 3+110_730_938+2*lower
    mhi = 3+110_730_940+2*upper
    assert 332_192_810-mhi-2 == HEIGHT
    assert 332_192_811-mlo < START_BITS-128
    assert 332_192_812*high2 < 2**28
    assert 2+mhi+56-166_096_405 < -6_000_000
    assert 22+STRIDE_BITS+6_000_000 < HEIGHT-1
    assert 22+mhi+STRIDE_BITS < 332_192_810
    assert 1+166_096_406+28-STRIDE_BITS <= -165
    assert 2*LEVEL+54+120 < HEIGHT-1 and (1+LEVEL)**2 < 2**54
    print("Step log bounds, population log bounds", mlo, mhi, HEIGHT, START_BITS-128)

    # Harmonic-integral enclosure for Euler's constant, then a Taylor enclosure.
    harmonic = sum(F(1, k) for k in range(1, 257))
    low = harmonic-8*high2-F(1, 512)
    high = harmonic-8*low2-F(1, 514)
    lo_exp = sum(low**j/factorial(j) for j in range(13))
    hi_exp = sum(high**j/factorial(j) for j in range(13))+F(2, factorial(13))
    assert 0 < low < high < 1 and F("1.781") < lo_exp < hi_exp < F("1.782")
    error = 1/(2*(24*low2)**2)
    lower = SLOTS*F("1.781")*24*(1-error)/332_192_811
    upper = SLOTS*F("1.782")*24*(1+error)/332_192_810
    assert LO < lower < upper < HI
    assert F("1.782")*24*high2*(1+error) < 30
    print("Normalized wheel endpoints", float(lower), float(upper))

    tail = 48*(F(1, 2**48)+F(1, 210*2**24))
    small = 60*(1+EPS)*tail/((HEIGHT-120)*low2)
    assert 166_096_406+120 < HEIGHT
    false = SLOTS*(small+F(1, 2**60)+EPS)*(1+EPS)
    assert false < F(1, 10**7)
    print("Composite union bound", float(false))


def fixed(mean, width=65_536, loose=False):
    rate = mean/SLOTS
    joint = 2*(rate*SIEVE_RATIO)**2+EPS
    if loose:
        joint = 2*(F(31, LEVEL)/F(".693147"))**2+EPS
    odd = width*((1-EPS)*rate-EPS)-width*(width-1)*joint
    assert 0 < odd < F(1, 2) and width*HI*RATIO*(1+EPS)**2/SLOTS < F(1, 2)
    # The product of the dyadic misses is a finite geometric average.
    length = SLOTS//width
    return 1-(1-(1-2*odd)**length)/(2*odd*length)-DEBIT


def progression(mean, groups=4, separate=False):
    misses = []
    for j in range(1, groups+1):
        n = SLOTS >> j
        upper = (HI if separate else mean)*RATIO*(1+EPS)/SLOTS
        odd = n*((1-EPS)*mean/SLOTS*(1-(n-1)*upper)-EPS)
        assert 0 < odd < 1
        misses.append(1-odd)
    return 1-prod(misses)-DEBIT


def schedules():
    end = F("1.1")
    assert 1-EPS > 4*65_535*SIEVE_RATIO**2*end/SLOTS
    derivative = 0
    for j in range(1, 5):
        n = SLOTS >> j
        linear = n*(1-EPS)/SLOTS
        quadratic = n*(n-1)*(1-EPS**2)*RATIO/SLOTS**2
        assert 2*quadratic > linear**2 and linear > quadratic*end
        miss = 1+n*EPS-linear*end+quadratic*end**2
        assert miss > 0
        derivative += (2*quadratic*end-linear)/miss
    assert derivative < 0
    for certificate in (fixed, progression):
        low, high = 1_000_000, 1_100_000
        while high-low > 1:
            mid = (low+high)//2
            if certificate(F(mid, 10**6)) >= F(1, 2):
                high = mid
            else:
                low = mid
        assert certificate(F(low, 10**6)) < F(1, 2) <= certificate(F(high, 10**6))
        assert F(1, 2) < certificate(LO) < certificate(HI)
        print(certificate.__name__, "floors, threshold millionths",
              float(certificate(LO)), float(certificate(HI)), low, high)
    controls = fixed(LO, loose=True), fixed(LO, 131_072), progression(LO, 3), progression(LO, separate=True)
    print("Loose fixed, next width, three strides, separate bounds", *(float(x) for x in controls))
    assert all(value < F(1, 2) for value in controls)
    assert 1-(1-F(131_072, 4*131_071*29))**63 < F(1, 2)


def prices():
    trials = median(HI*RATIO*(1+EPS)/SLOTS), median(LO*(1-EPS)/SLOTS)
    print("Independent trial count", trials)
    plans = (("fixed", 127*65_536, 143, 127*START_BITS//8),
             ("stride", 15*SLOTS//16, 23, 4*(START_BITS+STRIDE_BITS)//8))
    for name, slots, visits, size in plans:
        print("Plan, slots, visits, random bytes", name, slots, visits, size)
        for ratio in (1, F(3, 2), 2):
            initial = (512_787_186+ratio*69_863_442)*SQUARE
            verify = min(664_385_614, 291_325_316+ratio*291_325_313)*SQUARE
            free = 290*86400-initial-verify-F(slots, 1000)
            years = [((initial+F(1, 1000))*n+verify+75*86400)/(365*86400) for n in trials]
            print("Ratio, seconds per reply and visit, direct years", ratio, free//23,
                  free//visits, *(round(float(y), 2) for y in years))


def small():
    stats = Counter()
    for a, P in ((5, 7), (7, 35)):
        D, X = 3**a, 3**(3*a-1)
        W = 3**((a+1)//2)*P
        step = 8*W*W
        base = W*W//49
        C, = [1+base*j for j in range(8*49)
              if (1+base*j) % 8 == 5 and (1+base*j) % 49 == 2]
        start = X//2+1+(C-X//2-1) % step
        labels = range(start, X, step)
        assert abs(2*step*len(labels)-X) < 2*step
        marks, flags = [], []
        for N in labels:
            prime = trial(N)
            K = (N-1)//(4*D)
            t = (K+D//2) % D-D//2
            assert prime == (sum_trace(a, K, N) == N-1 and clear_gap(t, (K-t)//D))
            marks.append(positive(N, 4) % 2)
            flags.append(int(prime))
            assert marks[-1] >= prime
        stats["labels"] += len(labels)
        stats["prime"] += sum(flags)
        stats["false marks"] += sum(marks)-sum(flags)
        for n in (2, 4):
            parity = [sum(marks[t:t+n]) % 2 for t in range(len(labels)-n+1)]
            pairs = list(product(parity, repeat=2))
            assert sum(x ^ y for x, y in pairs) == 2*sum(parity)*(len(parity)-sum(parity))
            stats["window pairs"] += len(pairs)
            for bound in (2, 3):
                rectangle(flags, n, 1, bound, stats)
    assert stats["strict"] and stats["wrong consecutive"]
    print("Small populations and stepped draws", dict(stats))


if __name__ == "__main__":
    constants()
    schedules()
    prices()
    small()
