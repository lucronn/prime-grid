"""Rational certificates for the prime-coordinate bounds in relations.md."""

from fractions import Fraction as Q
from math import ceil

from cf_sieve import prime_quotients
from overlap import SIEVE
from probe import DAYS, LO, M, YEAR


DISCOUNT = 375_805
HEIGHT = 2*M - 2
TRIALS = 4_972_340
BANDWIDTH = 320_000_000_000


def log_interval(x):
    """Bounds on log(x) for rational 1 ≤ x ≤ 2 by the atanh series."""
    assert 1 <= x <= 2
    z = (x-1)/(x+1)
    lower = sum(2*z**j/j for j in range(1, 28, 2))
    return lower, lower + 2*z**29/(29*(1-z*z))


def log2_upper(x):
    exponent = x.numerator.bit_length() - x.denominator.bit_length()
    if x < 2**exponent:
        exponent -= 1
    assert exponent >= 0
    return exponent + log_interval(x/2**exponent)[1]/log_interval(Q(2))[0]


def prime_discount():
    counts, sums = prime_quotients(SIEVE)
    # The convex function log₂(26/log₂ p) lies below the band secant.
    heights = {j: log2_upper(Q(SIEVE, j)) for j in range(1, SIEVE+1)}
    loss = heights[1]  # p = 2
    for j in range(2, SIEVE+1):
        lo, hi = 2**(j-1), 2**j
        count = counts[hi]-counts[lo]
        offset = Q(sums[hi]-sums[lo]-count*lo, hi-lo)
        loss += heights[j-1]*(count-offset) + heights[j]*offset
    assert loss < DISCOUNT
    print("TF26 count, upper log2 discount, net exponent",
          counts[2**SIEVE], float(loss), M-1-DISCOUNT)
    return counts[2**SIEVE]


def row_prices():
    count = prime_discount()
    net = M-1-DISCOUNT
    largest = 104_626_500_000_000
    assert count*log2_upper(Q(largest, SIEVE)) < net
    crossing = 7_019_975
    assert crossing*log2_upper(Q(2*M, SIEVE)) < net
    # r·2^(net/r) decreases up to net·log(2).
    assert count < crossing < net*LO
    total = min(crossing*2*M, (crossing+1)*HEIGHT)
    assert largest*count > 414_090_000_000_000_000_000
    print("TF26 lower bits for one row and total", largest, largest*count)
    print("general rank under 2m-bit cap, total bits at any cap", crossing+1, total)
    for name, bits in (("TF26", largest*count), ("all primes", total)):
        seconds = Q(bits, 8*BANDWIDTH)
        print(name, "one write seconds and complete median bandwidth-years",
              float(seconds), float(seconds*TRIALS/(YEAR*86400)))
    # Combining TF26 input labels of bounded size with paid operations.
    for limit in (26, 2**40):
        extra = count*log2_upper(Q(limit, 26))
        print("input bit cap, paid binary operations", limit, ceil(net-extra))
    seconds = Q(M-1)*Q(66_899_224, 10**10)
    print("parity days for h gates and years for median + independent replay",
          float(seconds/86400), float((TRIALS*seconds/86400+DAYS)/YEAR))


if __name__ == "__main__":
    row_prices()
