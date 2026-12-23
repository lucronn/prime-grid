"""Finite error and price checks for the real quadratic orders in regulator.md."""

from fractions import Fraction as Q
from math import exp, factorial, log, log2, prod

from overlap import MAX_SURVIVORS, MIN_SURVIVORS, RAW, SIEVE, sieve_size
from probe import DAYS, HI, LO, M, YEAR, check_constants, exp_upper
from structure import primes_through


BLOCK = 3 * RAW // 2
SMOOTH_BITS = 1024
TRUNC_BITS = 15 * M // 16
TRIAL = 2**SIEVE
BOUND = 2**18


def character_tail():
    """Uniform Burgess shift and primitive-conductor bounds, in log base two."""
    a = 15*M // 32
    b = 13*M // 32
    assert a + Q(5*M, 4) < 2*M-1
    assert 1 + a + b - TRUNC_BITS < -Q(M, 20)-1
    assert Q(2*M, SIEVE*TRIAL) < Q(1, 5)
    local = (2 + Q(1, 8192)) * (1 + Q(1, 8192))**3
    assert local < 2 * (1 + LO/1000)
    # For f <= 2^(m/8) the normalized fourth moment is at most
    # 16 * 2^(1.198m), including prime powers and paired shifts.
    fourth = Q(1198*M, 1000)
    assert 2*M - 2*b < fourth
    assert Q(9*M, 8) + Q(15*M, 8) * Q(1001, 26000) < fourth
    assert 4*(1+a*HI)*16 < 2**34
    assert 34 + fourth - a - TRUNC_BITS < -Q(M, 5)-4
    # Remove imprimitive factors from the remaining sums.
    assert 2 + 2*M*HI < 2**28
    assert M + 28 - Q(25*M, 26*8) - TRUNC_BITS < -Q(M, 20)
    assert M + 28 - Q(5*M, 4) < -Q(M, 20)
    assert 28 - Q(M, 20) < -8_300_000


def completion():
    """Rankin's inequality and a second moment for non-smooth terms."""
    w = SMOOTH_BITS
    assert 1 + w*HI < sum(Q(7**j, factorial(j)) for j in range(14))
    assert exp_upper(HI/w) < Q(102, 100)
    assert 2 / (1-Q(51, 100)) < 5
    assert Q(105, 1)/LO - Q(TRUNC_BITS, w) < -151_900
    assert 1 + 2*TRUNC_BITS*HI < 2**28
    assert TRUNC_BITS + 3*28 - (M-2) < -10_000
    diagonal = (12*(1 + w*HI) + 9) / 2**w
    risk = BLOCK * 2**80 * (diagonal + Q(1, 2**10_000))
    assert risk < Q(1, 2**900)
    # Uniform upper bound on the off-diagonal in each prime moment,
    # including the moment threshold, number of positions and coefficients.
    assert 21 * 2**12 < 2**17 and BLOCK < 2**28
    assert 1 + 800*w*HI < 2**20
    assert 28 + 20 + 400*(w+34) - (M-2) < -10_000


def variance_bound(z, primes):
    """Round the finite sum up and bound the tail by partial summation."""
    end = max(BOUND, z)
    scale = 10**16
    head = sum((scale + p*p - 1)//(p*p) for p in primes if p > z)
    bits = end.bit_length()-1
    assert end == 2**bits and (2*end + bits + 1)*HI < Q(1387, 1000)*end
    return Q(head, scale) + Q(2774, 1000)/(end*bits*LO)


def accuracy():
    primes = primes_through(BOUND)
    # z, upper bound on sum p^-2 in units 10^-11, threshold, half-moment, error.
    cases = [
        (448, 31_500_000, Q(138, 1000), 30, Q(15, 100)),
        (512, 26_600_000, Q(138, 1000), 36, Q(15, 100)),
        (4096, 2_700_000, Q(138, 1000), 353, Q(15, 100)),
        (4096, 2_700_000, Q(485, 10_000), 44, Q(5, 100)),
        (4096, 2_677_000, Q(3908, 100_000), 29, Q(4, 100)),
        (TRIAL, 230, Q(398, 10**6), 34, Q(4, 10_000)),
    ]
    for z, units, threshold, h, error in cases:
        variance = Q(units, 10**11)
        assert variance_bound(z, primes) < variance
        assert threshold > Q(1, 2**12) and h <= 400
        log_error = threshold + Q(1, 2*z)
        assert exp_upper(log_error) - 1 + Q(1, 2**35) < error
        moment = prod(range(1, 2*h, 2)) * (variance / threshold**2)**h
        risk = BLOCK * moment + Q(1, 2**899)
        print("cutoff, relative error, log2 block risk",
              z, float(error), round(log2(float(risk)), 5))
        assert risk < Q(1, 10_000)
        if z == 4096 and error == Q(15, 100):
            assert risk < Q(1, 2**481)


def period_bounds():
    # P_z >= 2V, R+ >= .85 P_z sqrt(N) when h+=1.
    assert (Q(85, 100) * Q(114, 1000))**2 > 2*Q(68, 1000)**2
    per_period = 2 * (M+1) * HI
    assert per_period < Q(68, 1000) * 2**32
    assert per_period * (4*M+9) * Q(101, 100) < Q(68, 1000) * 2**61
    # If both relative errors are at most 15%, the two score intervals
    # remain disjoint even with 1% extra numerical error in the ratio.
    assert (Q(101, 100) / Q(85, 100)**2)**2 < 2
    assert (Q(99, 100) * 2 / Q(115, 100)**2)**2 > 2


def price():
    # Each endpoint and the gap to its mean bound are scaled by 3/2.
    low = 3*MIN_SURVIVORS // 2
    high = 3*MAX_SURVIVORS // 2
    risk = Q(2, 3)*sieve_size() + Q(1, 2**254) + Q(1, 2**481)
    assert risk < Q(454, 10**6)
    prior = exp(0.5772156649015329) * SIEVE / (2*M)
    print("supply, risk, break-even recall", low, high, float(risk),
          -log(.5-float(risk))/(low*prior))
    for recall in (Q(1, 2), Q(3, 5), Q(3, 4), Q(1)):
        rate = Q(178, 100) * SIEVE * low * recall / (2*M)
        success = 1 - 1/sum(rate**j/factorial(j) for j in range(14)) - risk
        print("assumed recall, conditional success floor", float(recall), float(success))
        if recall == Q(3, 4):
            assert success > Q(583, 1000)
    reserve = 75 + 2*DAYS
    duration = reserve + Q(198*high, 100*86400)
    print("seconds per survivor, days at 1.98s", float((YEAR-reserve)*86400/high),
          float(duration))
    assert duration < YEAR


if __name__ == "__main__":
    check_constants()
    character_tail()
    completion()
    accuracy()
    period_bounds()
    price()
