"""Full-line traffic ceilings for explicit progression and tuple lists."""

from fractions import Fraction as F
from math import ceil, comb, factorial

from flint import arb, ctx

import prime_norm_window_sampler_records as records


BUDGET = 8*records.RATE*records.YEAR
LONG = records.LIMIT
SHORT = 30_613_112
ORDER = 17


def partitions(k, j):
    """Unordered partitions into nonempty classes, checked by inclusion-exclusion."""
    counts = [1]+[0]*j
    for _ in range(k):
        counts = [0]+[h*counts[h]+counts[h-1] for h in range(1, j+1)]
    surjections = sum((-1)**h*comb(j, h)*(j-h)**k for h in range(j+1))
    assert factorial(j)*counts[j] == surjections
    return counts[j]


def residue_check():
    """A phase retained by either partial sum disappears when they combine."""
    for k in range(3, 22):
        terms = [(-1)**(j-1)*60*factorial(j-1)*partitions(k, j) for j in range(1, 6)]
        assert sum(terms[:2]) == 60*(2-2**(k-1))
        assert sum(terms[:2]) % 240 == sum(terms[2:]) % 240 == 120
        assert sum(terms) % 7200 == 0
    counts = [partitions(ORDER, j) for j in (3, 4, 5)]
    assert (1440*counts[-1]) % 3600 != 0
    print('residue checks', 19, 'partitions at order', ORDER, counts)


def moments(limit, order=ORDER):
    """Reuse the eight-band mass and common-factor bounds at a conservative cutoff."""
    assert limit % 8 == 0 and limit <= LONG
    assert 2*limit+2-records.START_BITS < -200
    assert 12/arb(2).log()+21*26*arb(2)**-26 < 30
    original = records.LIMIT
    try:
        records.LIMIT = limit
        bands, small, large = records.band_inputs()
        lower = records.lower_moments(bands, small, large)
    finally:
        records.LIMIT = original

    # The marked lower bound is additive in the number of prime factors.
    period_mean = int(lower[15]-lower[2])-1
    period_second = records.second_moment(small, large, 15)
    # For raw counts add the complementary weight (1-log_Z d)_+.
    # The next band's marked-prime deficit already bounds that weight.
    exact_mean = int(lower[order+1]-lower[order-1])-1
    power = [small**h/factorial(h) for h in range(order+1)]
    exact_second = power[order]
    for g in range(order):
        light = power[order-g]
        heavy = power[order-g-1]
        exact_second += power[g]*((light+large*heavy)**2+large*heavy**2)

    def rounded(mean, second):
        relative = int(second/mean**2)+1
        assert mean > 0 and relative*mean**2 > second+F(1, 2**60)
        return mean, relative

    return rounded(period_mean, period_second), rounded(exact_mean, exact_second)


def ceiling(draws, width, moments, unit):
    """Grant the whole year to each line. A successful line must fit all its records."""
    mean, relative = moments
    threshold = F(BUDGET, mean*unit)
    assert threshold < width <= 2**26
    variance = width*relative
    one = variance/(variance+(width-threshold)**2)
    union = draws*one
    assert union < F(1, 2)
    return ceil(union*10**6)


def controls():
    for limit, plans in ((LONG, ((4, 2621440), (3, 4718592), (2, 26214400))),
                         (SHORT, ((4, 24117248), (3, 59768832), (2, 65011712)))):
        periods, exact = moments(limit)
        print('level bits, moments for periods and fixed-order tuples', limit, periods, exact)
        for draws, width in plans:
            full = ceiling(draws, width, periods, limit)
            triple = ceiling(draws, width, exact, 64*partitions(ORDER, 3))
            fourth = ceiling(draws, width, exact, partitions(ORDER, 4))
            fifth = ceiling(draws, width, exact, partitions(ORDER, 5))
            print('draws, width, union ceilings per million: periods, triples, quads, quints',
                  draws, width, full, triple, fourth, fifth)

    # Counterexample to applying the period-volume charge to compressed hit records.
    per_slot = arb('.041')*(records.LEVEL_BITS*arb(2).log()+251)+1
    slots = 3*4718592
    seconds = per_slot*slots*8/records.RATE
    assert seconds < 1110 and seconds/7490428 < arb('.00015')
    print('64-bit hit list on three long lines, expected traffic seconds below', float(seconds))


if __name__ == '__main__':
    with ctx.workprec(180):
        residue_check()
        controls()
