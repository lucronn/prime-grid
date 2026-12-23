"""Finite character and cost bounds for the hypothetical bit in overlap.md."""

from fractions import Fraction as Q
from math import ceil, comb, exp, factorial, log, log1p

from probe import DAYS, EULER, HI, LO, M, YEAR, check_constants, exp_upper


WIDTH = 128
X = 2**WIDTH
BIAS = Q(1, 256)
SIEVE = 26
RAW = 100_000_000
MIN_SURVIVORS = 5_600_000
MAX_SURVIVORS = 6_900_000
LIMIT = 20_000_000
PAIRS = 48


def moment(j, odd_only):
    size = (WIDTH+1)*HI
    harmonic = 1 + (size/2 if odd_only else size)
    diagonal = Q(2, X)**j * harmonic**comb(2*j, 2)
    off_diagonal = (2*X)**j * (1 + 2*j*size)
    return diagonal / BIAS**(2*j), off_diagonal / BIAS**(2*j)


def short_arguments(split, odd_only=False):
    # Direct character sums for squarefree d up to 2^224.
    assert 2**112 * (1+224*HI) < X*BIAS
    rho, remainder = moment(1, odd_only)
    # On [2^j,2^(j+1)) j<m, a divisor occurs with probability <=3/2^j.
    small = 3 * (M*rho/2 + 4*remainder/2**224)
    fourth, boundary = moment(4, odd_only)
    # Two mod-four progressions, each d>=2^m occurs at most once.
    middle = 2**(split+1) * fourth + Q(1, 2**256)
    assert 8*boundary < 2**1024 and M > 1024 + 256
    # Group larger d by c=N/d on a progression of step 2^(m+1).
    count = Q(1, 2**(split-2+int(odd_only)))
    large = (1 + M*HI + count)*rho + count*remainder
    total = small + middle + large
    print(f"split={split}, odd harmonic={odd_only}, log2 upper bounds",
          [round(log(float(x), 2), 5) for x in (small, middle, large, total)])
    assert total < Q(1, 2**(66 if odd_only else 48))
    return total


def blind_cases():
    # f <= 2^(m/4) leaves at least 2^(m/2-3) candidates for the prime.
    assert M % 12 == 0
    free = M//2 - 3
    upper = 4 * (1 + Q(1, 2**36)) / ((free-64) * LO)
    assert upper < Q(7, 10**8)
    # The other two ranges and all endpoint costs are exponentially smaller.
    assert M//4 > 300
    return upper / 2**SIEVE + Q(1, 2**256)


def sieve_size():
    assert 2**(SIEVE+1) + SIEVE + 256 < M-2
    scale = 10**10
    gamma_lo = Q(sum(scale//i for i in range(1, 4097)), scale) - 12*HI - Q(1, 4096)
    euler_lo = Q(178, 100)
    assert sum(gamma_lo**j / factorial(j) for j in range(10)) > euler_lo
    correction = Q(141, 100)/(SIEVE*LO) + Q(3, 2**(SIEVE//2))
    v_lo = 2 / (EULER * SIEVE * HI * exp_upper(correction))
    v_hi = 2 * exp_upper(correction) / (euler_lo * SIEVE * LO)
    assert Q(57, 1000) < v_lo < v_hi < Q(68, 1000)
    print("survivor fraction bounds", float(v_lo), float(v_hi))
    gap = min(RAW*Q(57, 1000) - MIN_SURVIVORS, MAX_SURVIVORS - RAW*Q(68, 1000))
    assert gap > 0
    return RAW*Q(68, 1000) / gap**2 + Q(1, 2**255)


def benchmark():
    check_constants()
    short_arguments(208)
    rare = short_arguments(221, odd_only=True)
    blind = blind_cases()
    size_error = sieve_size()
    pass_rate = Q(5, 8) + BIAS
    false = MAX_SURVIVORS * pass_rate**PAIRS
    mean = MAX_SURVIVORS / (1 - pass_rate) + PAIRS
    gap = LIMIT - mean
    assert gap > 0 and 2*gap**2 > 256*HI*MAX_SURVIVORS*(PAIRS-1)**2
    failure = size_error + RAW*(rare + blind) + false + Q(1, 2**256)
    print("sieve size, bias, blind, false pass, combined budget risks",
          [float(x) for x in (size_error, RAW*rare, RAW*blind, false, failure)])
    print("mean query bound, maximum", float(mean), LIMIT)
    lower_p = Q(178, 100) * SIEVE / (2*M)
    value = MIN_SURVIVORS * lower_p
    discovery = 1 - 1 / sum(value**j / factorial(j) for j in range(12)) - failure
    assert discovery > Q(1, 2)
    prior = exp(0.5772156649015329)*SIEVE/(2*M)
    tests = ceil(log(0.5)/log1p(-prior))
    print(f"TF{SIEVE} scenario: p={prior:.11g}, median tests={tests}, "
          f"T4-years with replay={float((tests+1)*DAYS/YEAR):.4f}")
    floor_p = -log(0.5 - float(failure)) / MIN_SURVIVORS
    print("conditional success floor, sufficient marginal", float(discovery), floor_p)
    reserve = 30 + 45 + 2*DAYS
    duration = Q(LIMIT, 86400) + reserve
    assert duration < YEAR
    print("days with one-second queries, break-even seconds per query",
          float(duration), float((YEAR-reserve)*86400/LIMIT))


if __name__ == "__main__":
    benchmark()
