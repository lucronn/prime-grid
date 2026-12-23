"""Rational certificates for the sparse-product scope and the screening budgets."""

from fractions import Fraction as Q
from itertools import combinations
from math import factorial, gcd, prod

from binomial_bounds import probability
from cycle_bit import SQUARE_SECONDS
from dyadic import N_BITS
from eta import BOUND, SUPPLY
from probe import DAYS, M, YEAR, exp_upper, log_error
from reciprocal import B, WIDTH, upper_tau
from theta_block import local_model


def band(terms, lower, upper, order, log_cap, affected):
    """A priori bound for the fraction with no prime in the selected band."""
    assert 41*(terms-1) < lower and 43*(terms-1) < 2*M-1
    assert lower > 26 and upper < M
    assert order % 2 and order*upper+200 < 27_572_276
    # Bound log(upper/lower) by a positive Taylor lower sum for exp(log_cap).
    assert sum(log_cap**j/factorial(j) for j in range(24)) > Q(upper, lower)
    error = log_error(lower)+log_error(upper)
    untouched = Q(lower, upper)*exp_upper(error)
    mass = log_cap+error
    assert mass < 4 and untouched < Q(1, 2)
    # At most exp(2*mass) < 3^8 < 2^13 total absolute weight in either sum.
    epsilon = (2*mass)**order/factorial(order)+Q(1, 2**100)
    # At most 2^40 factors × 2^28 exponent pairs × 2^81 bits per difference.
    assert 40+28+81+B.bit_length()+100 < lower
    center = 1-affected-untouched
    assert center > 0
    variance = untouched*(1-untouched)/B + (1+2*untouched)*epsilon
    failure = variance/center**2
    assert failure+Q(1, 2**100) < Q(1, 10000)
    print("terms, A ceiling, Bonferroni error, fraction, failure", terms,
          float(untouched), float(epsilon), float(affected), float(failure))


def finite_periods():
    """Count untouched positions for complete CRT periods and check both moments."""
    checks = 0
    for primes in ((7, 11, 13), (7, 11, 13, 17)):
        period = prod(primes)
        for width in (2, 3, 5):
            for step in (1, 4):
                untouched = [sum(gcd(i+j*step, period) == 1 for j in range(width))
                             for i in range(period)]
                single = prod(1-Q(1, p) for p in primes)
                pair = prod(1-Q(2, p) for p in primes)
                assert pair <= single**2
                assert sum(untouched) == period*width*single
                assert sum(y*(y-1) for y in untouched) == period*width*(width-1)*pair
                for size, target in ((1, single), (2, pair)):
                    total = 0
                    for h in range(len(primes)+1):
                        total += sum(Q((-size)**h, prod(s)) for s in combinations(primes, h))
                        assert (-1)**h*(total-target) >= 0
                checks += 1
    print("complete CRT checks", checks)


def prices():
    lower = probability()
    square = SUPPLY*8*(Q(1, BOUND**2)+Q(1, 30*BOUND))
    path = (N_BITS-2+6*BOUND.bit_length()+4)*SQUARE_SECONDS
    seconds = (YEAR-76)*86400-2*path
    print("exact and threshold floors, cost per position, equal-split cost per bit",
          float(lower), float(lower-square), float(seconds/SUPPLY), float(seconds/(2*SUPPLY)))
    assert 41*2_699_999*3 < N_BITS-1 and 43*2_699_999 < N_BITS-1
    # Pair error in the fixed strip, converted from raw fraction to a screened block.
    exponent = M//2+upper_tau(3*M//2+1)-(WIDTH-1)+28
    assert exponent < -25_762_800
    adjusted = local_model(B, 2)-Q(1, 2**128)-Q(1, 2**200)
    cap = (YEAR-75-2*DAYS)*86400
    print("strip double-small exponent cap, floor, weighted cap, scalar cap, split",
          exponent, float(adjusted), float(cap), float(cap/B), float(cap/(2*B)))


if __name__ == "__main__":
    prices()
    band(1000, 41000, 820000, 33, Q(299574, 100000), Q(94, 100))
    band(10000, 410000, 1230000, 21, Q(109862, 100000), Q(65, 100))
    finite_periods()
