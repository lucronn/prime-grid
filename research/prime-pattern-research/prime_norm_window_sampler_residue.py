"""Root-free selection from shuffled sparse marks, including empty panels."""

from collections import Counter
from itertools import permutations
from math import comb

from flint import arb, ctx

from prime_norm_prefix import LOSS
from prime_norm_window_sampler import calendar, prime_density
from prime_norm_window_sampler_bulk import LEVEL_BITS, START_BITS
from prime_norm_window_sampler_log import DEBIT, first_feasible
from prime_norm_window_sampler_smooth import effective


def missed(width, modulus, limit):
    """Coefficient of each mark count on the unique all-zero response path."""
    coeff = [1]+[0]*limit
    size = 1
    while size < width:
        result = [0]*(limit+1)
        for count in range(0, min(size, limit)+1, modulus):
            ways = comb(size, count)
            for other in range(0, min(size-1, limit-count)+1, modulus):
                result[count+other] += ways*coeff[other]
        coeff = result
        size *= 2
    assert size == width
    return coeff


def violations(width, modulus, k):
    """Find counts that fail to attain the reciprocal chord through k and k+1."""
    failures = missed(width, modulus, 2*k)
    return [m for m in range(1, 2*k+1)
            if failures[m]*k*(k+1) > comb(width, m)*(m-k)*(m-k-1)]


def select(data, modulus):
    lo, hi = 0, len(data)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if sum(data[lo:mid]) % modulus:
            hi = mid
        else:
            lo = mid
    return lo


def miniature():
    checks = Counter()
    for width in (2, 4, 8, 16):
        for modulus in range(2, 9):
            losses = Counter()
            for mask in range(1 << width):
                data = [(mask >> j) & 1 for j in range(width)]
                slot = select(data, modulus)
                losses[mask.bit_count()] += 1-data[slot]
                checks['subsets'] += 1
            for m, count in enumerate(missed(width, modulus, width)):
                assert count == losses[m]
                assert m % modulus == 0 or count == 0
                if modulus == 2 and m % 2 == 0:
                    assert count*width*(m+1) == comb(width, m)*(width-m)
                checks['coefficients'] += 1
    # Count named positions separately. They may refer to repeated labels.
    width = 8
    for modulus in (2, 3, 4, 6, 7):
        m = modulus
        hits = Counter()
        for marked in permutations(range(width), m):
            data = [int(i in marked) for i in range(width)]
            slot = select(data, modulus)
            if data[slot]:
                hits[marked.index(slot)] += 1
            checks['injections'] += 1
        assert len(hits) == m and len(set(hits.values())) == 1
    print('miniature', dict(checks))


def floor(draws, level, parity):
    two = arb(2)
    width = 2**26
    # Opposite endpoints keep the occupancy and density estimates independent.
    rho = prime_density(arb('.04049846092782'))
    mean = (width-1)*(1+two**-20)*(1+two**-122)
    mean /= arb('.04049846092781')*effective(level)*two.log()
    if parity:
        k = 2*int(((1+mean)/2).floor().unique_fmpz())
        single = width*rho*(2*k+2-mean)/((k+1)*(k+3))
    else:
        k = int(mean.floor().unique_fmpz())+1
        single = width*rho*(2*k-mean)/(k*(k+1))
    debit = LOSS+DEBIT
    net = 1-(1-single)**draws-arb(debit.numerator)/debit.denominator-draws*two**-128
    return net, k


def physical():
    width = 2**26
    # Fisher-Yates with rejection from independent 32-bit words.
    words = width+2**21
    overflow_log2 = words*arb('1.015625').log()/arb(2).log()-2**21
    assert overflow_log2 < -500000
    for draws, original in ((4, 30_613_116), (3, 40_818_244), (2, 73_641_981)):
        exact, k = floor(draws, original, False)
        assert floor(draws, original-1, False)[0] < arb('.5') < exact
        failed = {q: violations(width, q, k) for q in range(2, 9)}
        modulus = min(q for q, counts in failed.items() if not counts)
        print('draws, cutoff, k, smallest passing modulus, net',
              draws, original, k, modulus, float(exact))
        print('first failing counts at smaller moduli',
              [failed[q][0] for q in range(2, modulus)])

        def parity_bound(level):
            return floor(draws, level, True)[0] if 4*level >= LEVEL_BITS else arb(0)

        level = first_feasible(LEVEL_BITS, parity_bound)
        print('parity cutoff, preceding and passing net',
              level, float(parity_bound(level-1)), float(parity_bound(level)))
        remaining = calendar(draws, width, 2*START_BITS+32*words)
        print('queries, seconds/query', 26*draws, float(remaining/(26*draws)))


if __name__ == '__main__':
    with ctx.workprec(180):
        physical()
    miniature()
