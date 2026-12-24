"""Bound extra tests avoided by ranking the same 85-bit survivors after height."""

from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import prod
from time import perf_counter, process_time


POOL = 4_093_353
QUOTAS = (1_539_276, 1_554_825)
ERROR_PPB = {2: 9_889, 120: 637_848, 840: 3_960_697}


def rational_bounds(ppb):
    """Enclose (exp(2 epsilon)-1)/(1-10^-6) by a geometric tail."""
    x = Fraction(2*ppb, 10**9)
    term = Fraction(1)
    partial = Fraction(0)
    for j in range(1, 7):
        term *= x/j
        partial += term
    tail = term*x/7/(1-x/8)
    safety = Fraction(10**6, 999_999)
    return partial*safety, (partial+tail)*safety


def ceilings():
    for order, ppb in ERROR_PPB.items():
        premium = (Decimal(2*ppb)/10**9).exp()-1
        delta = premium/Decimal(".999999")
        low, high = rational_bounds(ppb)
        print("Order and unconstrained premium in ppm", order, round(premium*10**6, 6))
        for quota in QUOTAS:
            limits = []
            for extra in (POOL-quota, 10_000, 0):
                skip = int(min(quota*delta/(1+delta), extra*delta))
                assert skip <= low*min(quota-skip, extra)
                assert skip+1 > high*min(quota-skip-1, extra)
                limits.append(skip)
            print("Quota, ceilings at full pool, 10000 extra, zero extra", quota, *limits)


def exact_counts():
    comparisons = matched = omitted = ties = 0
    for size in range(1, 6):
        for heights in combinations_with_replacement((2, 1), size):
            for noise in product((1, 2), repeat=size):
                weights = [a*b for a, b in zip(heights, noise, strict=True)]
                for quota in range(1, size+1):
                    baseline = sum(weights[:quota])
                    miss = prod(16-w for w in weights[:quota])
                    for count in range(quota+1):
                        skipped = quota-count
                        for chosen in combinations(range(size), count):
                            comparisons += 1
                            swaps = sum(i >= quota for i in chosen)
                            assert swaps <= min(count, size-quota)
                            if skipped == 0:
                                gain = sum(weights[i] for i in chosen)-baseline
                                assert quota*gain <= swaps*baseline
                            # Clear the common denominator 16**quota.
                            other = 16**skipped * prod(16-weights[i] for i in chosen)
                            if other <= miss:
                                matched += 1
                                omitted += skipped > 0
                                ties += other == miss
                                # Premium 1 and maximum probability 1/4 give delta 4/3.
                                assert 3*skipped <= 4*swaps
    assert 0 < min(omitted, ties) < matched < comparisons
    print("Comparisons, matching or beating, fewer tests among matches, ties",
          comparisons, matched, omitted, ties)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    cpu, wall = process_time(), perf_counter()
    with localcontext() as context:
        context.prec = 60
        ceilings()
    exact_counts()
    print("CPU and wall seconds", process_time()-cpu, perf_counter()-wall)
