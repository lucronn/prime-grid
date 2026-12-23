"""Rational bounds on random-curve and order screens in curve.md."""

from fractions import Fraction as Q
from math import ceil, factorial

from order import divisor_bound, root_upper, scenario, tail_mass
from probe import (DAYS, HI, LO, M, SIEVE_BITS, SMALL_ERROR, YEAR, check_constants,
                   exp_upper, inverse_product, log_error)


TRIALS = 2**40
SIEVE_ERROR = Q(3, 10**8)


def hasse_probability(bits, degree, support):
    """Per prime and trial, for log2(q) >= bits. All terms decrease."""
    sigma = divisor_bound(degree, support, refined=True)
    assert sigma < 2**50 and 12 <= degree <= 24 and 2152 <= bits <= 6000
    assert Q(2, bits) < 2*LO/(3*degree) and Q(1, bits) < LO/6
    # At t=log2(q)>=84 the Kronecker number is below t^2 sqrt(q)/10.
    length = (SIEVE_BITS + 2)*HI + 2
    assert length * (length/2) / 3 < Q(SIEVE_BITS**2, 10)
    bad = Q(13, 2**bits)
    smooth = (50*bits**2 + 3)*sigma*root_upper(Q(1, 2**(2*bits)), 3*degree)
    large = 300*bits*2**support * root_upper(Q(1, 2**bits), 6)
    return sigma, bad + smooth + large


def combined(bits, degree, support):
    sigma, event = hasse_probability(bits, degree, support)
    loss = (2*M//bits) * TRIALS * event
    assert loss < 1 - SIEVE_ERROR
    # Count all progressions through 2^bits. The few larger order primes
    # cost at most their full reciprocal mass plus an endpoint per prime.
    inverse = inverse_product(bits)
    assert inverse < 4000 < sum(Q(9**i, factorial(i)) for i in range(16))
    assert 43 * bits + 128 < 2**18
    extra = tail_mass(bits, 34, divisor_bound(34, 68, refined=True))
    error = 4000 * (Q(9**43, factorial(43)) + extra + Q(2, 2**128))
    assert error < SIEVE_ERROR
    survival = (1 - loss - SIEVE_ERROR) / inverse
    gain = Q(bits, SIEVE_BITS) * exp_upper(log_error(SIEVE_BITS))
    gain *= (1 + SMALL_ERROR) / (1 - loss - SIEVE_ERROR)
    print(f"a={support} b={bits} d={degree} sigma bound={float(sigma):.10g}, "
          f"event={float(event):.9g}, loss={float(loss):.9g}, "
          f"order tail={float(extra):.9g}, relative error={float(error):.9g}")
    print(f"survival floor={float(survival):.10g}, gain cap={float(gain):.10g}")
    for free in (2**18, 2**20, M-2-160_000_000, M-2):
        prime = 4 * (1 + Q(1, 2**36)) / ((free - 64) * LO * survival)
        print(f"n={free}, prime cap={float(prime):.10g}, 12-test cap={float(12*prime):.10g}")
    assert gain < (30 if support == 32 else 100) and 12*prime < Q(1, 2)
    scenario(gain, prime)


def main():
    check_constants()
    assert 2*M < 2**29
    # For all four choices d <= 24, the slowest exponential is 2^(-z/36).
    assert Q(2, 3*24) == Q(1, 36)
    assert 13 + (50*2**58 + 3)*2**50 + 300*2**29*2**68 < 2**120
    assert (2*M - 1)//36 > 9_000_000 + 120 + 80
    for parameters in ((2400, 12, 32), (6000, 24, 68),
                       (2152, 12, 32), (4376, 21, 68)):
        combined(*parameters)
    # Idealized cost of literal full-length draws on one input.
    traffic_years = Q(TRIALS * (2*M//8), 320*10**9 * 86400) / YEAR
    print(f"one full literal draw per trial, T4-years/input={float(traffic_years):.6f}")
    assert (YEAR - DAYS) // DAYS == 12


if __name__ == "__main__":
    main()
