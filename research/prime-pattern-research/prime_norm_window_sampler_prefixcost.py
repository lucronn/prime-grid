"""First-strike prefix concentration with a second moment for mixed triples."""

from itertools import combinations
from math import comb

from flint import arb, ctx

from prime_norm_window_sampler_forecast import EARLY, N, PIVOT, SEGMENTS, TOP, WIDTH
from prime_norm_window_sampler_thirdshare import diagonal, intervals

TWO = arb(2)


def jitter_checks():
    """Test triangular coordinates for pairs of intervals and the three wrap choices."""
    pairs = list(combinations(range(12), 2))
    tested = 0
    for (s, t), (u, v) in combinations(pairs, 2):
        first, second = set(range(s, t)), set(range(u, v))
        if not first-second:
            first, second = second, first
        i, j = min(first-second), min(second)
        assert i in first and i not in second and j in second
        tested += 1
    for start in range(17):
        for displacement in range(17):
            for delta in range(17):
                difference = (start+displacement+delta) % 17-start
                assert displacement+delta-difference in (0, 17, 34)
                tested += 1
    print("jitter checks", tested)


def forecast():
    movement = arb("3.014e-9")
    pivot = arb(PIVOT)
    ln2 = TWO.log()
    mean = pair = triple = weight = diag2 = diag3 = missed = variance = arb(0)
    mixed = mixed_sqrt = survival_second = arb(0)
    critical = (1-1/TWO.sqrt())/2
    for n, low, high, lower, upper, theta, left, right, bound in intervals():
        t = high.log()/ln2
        log_mean = (n/lower).log()/ln2
        single = N*left*(1-(-bound).exp())*log_mean
        pair_floor = comb(WIDTH, 2)*SEGMENTS**2*right**2*lower**2*log_mean/n
        a, b = 1/high, 1/low
        second = (a+b)*upper-n*a*b
        third = (a*a+a*b+b*b)*upper-n*a*b*(a+b)
        triple_cap = N**3*left**3*t*third/6
        active = single-pair_floor+triple_cap
        v = active/theta
        slope = 3-4*v
        assert v > 0 and slope > 0
        mean += slope*active+2*v**2*theta
        pair += slope*comb(N, 2)*left**2*t*second
        triple += slope*triple_cap
        # For p <= q, Cov(1_live(p),1_live(q)) = A_q*(1-A_p).
        mass = upper*t*slope
        survival_second += (2*weight*mass+mass**2)*left*(1-right)
        weight += mass
        _, d3 = diagonal(low, movement)
        # Two index pairs remaining after removal of the disjoint-index product.
        diag2 += (t*slope)**2 * (comb(WIDTH, 2)*SEGMENTS**4*third
                                  + WIDTH**3*SEGMENTS**4*third/low)
        diag3 += upper*(t*slope)**2*N*d3
        correction = slope*t*third*N**3/(2*WIDTH)
        mixed += correction
        mixed_sqrt += correction*high.sqrt()
        r = min(critical, N/low)
        variance += n*t**2*r*(1-r)*(1-2*r)**2
        missed += upper*t**2*N
    # Separate equal and different intervals between rows of a repeated index.
    repeat = 1+2*TOP*movement/((SEGMENTS-1)*(1-movement))+TWO**-100
    correction2 = 9*(1+TWO**-4)**2*mixed**2+repeat*mixed_sqrt**2/comb(SEGMENTS, 2)
    sd = (survival_second*N*(1+movement)/(1-movement)).sqrt()+TWO**-100
    mean += EARLY+repeat*mixed
    assert (11*TWO**-40).exp()/(1-1/pivot)**3 < 1+4/pivot
    for r, cap, diag in ((2, pair, diag2), (3, triple, diag3)):
        collisions = r*r*(arb(".5")/N+(TWO**-20+movement)/WIDTH)
        inflation = (1+4/pivot)*(1+arb("2.33")*collisions)
        clip = r/(pivot*arb(".624")**r)
        mean += clip*cap+TWO**-100
        if r == 3:
            assert clip+7/pivot < 20/pivot
            diag += correction2+2*cap*(repeat*mixed)*20/pivot
        sd += ((inflation-1+2*clip)*cap**2+diag+TWO**-100).sqrt()
    assert SEGMENTS/(2*(pivot-1)**2)+TWO**-100 < TWO**-39
    assert mean < 215_976_084 and sd < 52_100
    assert missed < 2_845_000_000 and variance < 2_224_000_000
    print("mixed mean, off-diagonal root bound, mean, SD, missed, centered",
          *map(float, (repeat*mixed, correction2.sqrt(), mean, sd, missed, variance)))
    for level in [216_100_000, 216_200_000, 216_300_000, 216_500_000, 217_000_000, 218_000_000]:
        slack = level-215_976_084
        probability = arb(52_100)**2/(arb(52_100)**2+slack**2)+TWO**-39
        print("compensator threshold and risk", level, float(probability))


if __name__ == "__main__":
    with ctx.workprec(192):
        jitter_checks()
        forecast()
