"""Interval and finite-law checks for selection using complete block observations."""

from fractions import Fraction
from itertools import combinations, product
from math import comb

from flint import arb, ctx

from prime_norm_prefix import H
from prime_norm_window_sampler_forecast import N, SEGMENTS, START_BITS, WIDTH
from prime_norm_window_sampler_local import SMALL
from prime_norm_window_sampler_occupancy import V_MIN, interval

TWO = arb(2)
with ctx.workprec(192):
    LOG2 = TWO.log()
    WALK = arb("3.014e-9")
EARLY = 4_706_284
WINDOW = 100_000
DRAWS = (
    # blocks, screening exponent, deviation budget, level, state bits, expected cap
    (4, 40, 2_000_000, 18_400_000, 50, ".435289"),
    (8, 56, 2_000_000, 23_500_000, 40, ".022540"),
    (24, 128, 4_000_000, 17_600_000, 40, ".043601"),
    (768, 2048, 8_000_000, 45_300_000, 40, ".417466"),
)


def inverse_density(z):
    x = z*LOG2
    return arb.const_euler().exp()*(x+1/(2*x))


def local_bounds():
    assert H == 332_192_840 and START_BITS == 219_000_000
    assert N == 768*16_384 and SMALL == 2**22
    assert 1/(2*LOG2**2-1/arb(22)**2) < arb("1.1")
    tiny = TWO**-300
    for groups, z, excess, level, bits, limit in DRAWS:
        n = N//groups
        assert n < SMALL and groups*n == N
        mass = n*(z-22+arb("3.3")/22)
        exponent = excess**2/(2*z*(mass+arb(excess)/3))
        assert exponent > 620*LOG2
        charge = WINDOW+EARLY+3*(mass+excess)+2*(level+1)
        assert charge+z < START_BITS-1000
        cap = inverse_density(z)/(level*LOG2)
        necessary = (arb(".5")/cap).ceil().unique_fmpz()
        assert (necessary-1)*cap+tiny < arb(".5")
        nprime = n/(arb(V_MIN)*109_499_000*LOG2)+tiny
        two_guesses = 2*cap+tiny
        stream = (groups*two_guesses+(groups-1)*WALK*(2*TWO**bits).sqrt()
                  *(two_guesses.sqrt()+nprime.sqrt())+SEGMENTS*TWO**-128)
        assert stream < arb(limit)
        print("blocks, exponent, tail bits, slack, two, necessary, mean primes, memory, stream",
              groups, z, float(exponent/LOG2), float(START_BITS-charge),
              float(two_guesses), necessary, float(nprime), bits, float(stream))


def conditional_bounds():
    n = 32*WIDTH
    for z, h in ((40, 334_000), (44, 384_000)):
        high, low = z*LOG2, 22*LOG2
        mean = n*(1+1/arb(SMALL))*((high+1/(2*high))/(low-1/(2*low))).log()
        assert mean < h < 2*mean
        rate = (h*(h/mean).log()+mean-h)/LOG2
        assert rate > 700
        count = arb("1.25506")*TWO**z/high
        growth = arb(SMALL+1)/(SMALL-n)
        endpoints = (EARLY+WINDOW+40
                     +h*(3*(1+(count*n/h).log())+2*growth.log())/LOG2)
        assert endpoints < 52_903_549-380_000
        assert 113_000_000+EARLY+WINDOW+3*z*h < H
        cap = inverse_density(z)/((H-34)*LOG2*(1-TWO**-560))
        necessary = (arb(".5")/cap).ceil().unique_fmpz()
        assert (necessary-1)*cap+TWO**-300 < arb(".5")
        assert 2*cap < arb("4.29204e-7" if z == 40 else "4.72072e-7")
        print("GRH exponent, mean, tail bits, endpoint charge, two, necessary",
              z, float(mean), float(rate), float(endpoints), float(2*cap), necessary)


def paired_strips():
    """Cover all starts, including the last valid one and every shorter strip."""
    sizes = [(SEGMENTS, 82), (WIDTH, 1749)] + [(SEGMENTS+WIDTH-1, 1749)]*2
    totals = []
    checks = 0
    for span, width in sizes:
        starts = list(range(0, span-width, width-31))+[span-width]
        assert starts[0] == 0 and starts[-1]+width == span
        for first in range(span):
            end = min(span, first+32)
            assert any(left <= first and end <= left+width for left in starts)
            checks += 1
        totals.append(len(starts))
    assert totals == [15, 10, 10, 10]
    n = 2*82*WIDTH
    assert 2*1749*SEGMENTS <= n
    mass = n*(15+arb("3.3")/25)
    excess, level = 1_300_000, 22_600_000
    tail = excess**2/(2*40*(mass+arb(excess)/3))
    charge = WINDOW+47_776_108+3*(mass+excess)+2*(level+1)
    assert tail > 620*LOG2 and charge+40 < START_BITS-1000
    cap = 2*inverse_density(40)/(level*LOG2)+TWO**-300
    upper = comb(sum(totals), 2)*cap+SEGMENTS*TWO**-128
    assert upper < arb(".006246")
    print("strip starts, windows, tail bits, slack, panel cap, full cap",
          checks, totals, float(tail/LOG2), float(START_BITS-charge),
          float(cap), float(upper))

    # Every distinct top-two maximum has a local witness. A sum can change the order.
    def top(scores):
        return sorted(range(len(scores)), key=lambda i: (-scores[i], i))[:2]

    negative = 0
    for scores in product(range(3), repeat=8):
        left, right = scores[:4], scores[4:]
        candidates = set(top(left)+top(right))
        assert candidates.issuperset(top(list(map(max, left, right))))
        pooled = top([x+y for x, y in zip(left, right)])
        negative += not candidates.issuperset(pooled)
    assert negative
    print("rank checks, failures for sum instead of max", 3**8, negative)


def live_grid():
    assert interval(32)[0] > arb(".624")
    reached = 7_000_000
    variance = N*(arb(1)/4+WIDTH*TWO**-351)*(1+WALK)/(1-WALK)
    survivors = variance/(variance+(N*arb(".624")-reached)**2)
    start = TWO**32
    flat = 4*SEGMENTS/start**2
    tail = arb("8.09")
    same = tail*N*((SEGMENTS-1)/(2*start)+WALK/(1-WALK)+SEGMENTS*TWO**-START_BITS)
    distinct = comb(N, 2)*tail/start
    spread = comb(N, 2)*SEGMENTS**2*40*tail/start**2
    assert 380_000+173_700 == reached*791//10_000
    assert TWO**200/TWO**START_BITS < TWO**-500
    loss = (survivors+flat+same/380_000+spread/(173_700-distinct)**2
            +TWO**-450+SEGMENTS*TWO**-128)
    print("small live set, flat, repeated mean, distinct mean, variance, exception",
          *map(float, (survivors, flat, same, distinct, spread, loss)))
    assert loss < arb(".00003042")
    # Distinct index pairs lead to linearly independent equations over each field.
    checks = 0
    for p in (7, 11, 13):
        slopes = set()
        for i, j in combinations(range(p), 2):
            direction = ((i+j) % p, (i*i+i*j+j*j) % p)
            assert direction not in slopes
            slopes.add(direction)
            checks += 1
    print("distinct normalized equations", checks)


def cut_control():
    """Exact walk with noisy copies and a two-state memory across each cut."""
    size = 11
    keep = Fraction(1, 8)
    base = Fraction(1, size)
    mass = [base*(1-keep)+keep*(i == 0) for i in range(size)]
    # At the middle state y the target is y, but its observable is just a parity.
    local = Fraction(4, size)
    changed = left = right = 0
    for op, offset in product(range(4), range(size)):
        joint = split_right = separated = Fraction()
        for x, y, z in product(range(size), repeat=3):
            h = x % 2
            bit = y % 2
            outgoing = (bit, bit ^ h, bit & h, bit | h)[op]
            first = (min(z, 5)+offset+outgoing) % size
            if y not in (first, (first+1) % size):
                continue
            xy, yz = mass[(y-x) % size], mass[(z-y) % size]
            joint += base*xy*yz
            split_right += base**2*xy
            separated += base**3
        assert separated <= local
        assert (joint-split_right)**2 <= 4*keep**2
        assert (split_right-separated)**2 <= 4*keep**2*local
        changed += joint != separated
        left += split_right != separated
        right += joint != split_right
    assert changed and left and right
    # With independent transitions but the final displacement disclosed, z reveals y.
    leaked = sum((z-(z-y) % size) % size == y for y, z in product(range(size), repeat=2))
    assert leaked == size**2 and local < 1
    print("44 toy selectors, changed, prefix effect, suffix effect, leakage cases",
          changed, left, right, leaked)


if __name__ == "__main__":
    ctx.prec = 192
    local_bounds()
    conditional_bounds()
    paired_strips()
    live_grid()
    cut_control()
