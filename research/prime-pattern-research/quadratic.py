"""Finite probabilities for quadratic.md. No large candidates are constructed."""

from fractions import Fraction as Q
from math import comb, factorial, prod

from overlap import (BIAS, LIMIT, MAX_SURVIVORS, MIN_SURVIVORS, PAIRS, RAW, SIEVE,
                     blind_cases, sieve_size)
from probe import DAYS, HI, LO, M, YEAR, exp_upper, inverse_product
from structure import primes_through


Y = 2**SIEVE
GENERATORS = primes_through(3700)[1:513]
LOW = 512
MID = 460
ROUNDS = 88
CALLS = 30_000_000
RESERVE = 75+2*DAYS


def price(name, risk, calls):
    x = Q(178, 100)*SIEVE*MIN_SURVIVORS/(2*M)
    success = 1 - 1/sum(x**j/factorial(j) for j in range(12)) - risk
    seconds = (YEAR-RESERVE)*86400/calls
    print(name, "risk", float(risk), "conditional success floor", float(success),
          "seconds per call", float(seconds))
    assert success > Q(1, 2)


def prefix(sieve_risk):
    # A 64-prime survivor has at least half of the 32-subsets below 2^m.
    assert sum(Q(159, 10)**j/factorial(j) for j in range(40)) > Q(M, SIEVE)
    assert Q(159, 10) + Q(141, 100)/(SIEVE*LO) + Q(3, 2**13) < 16
    crowded = Q(10*RAW*16**32, factorial(32)*comb(64, 32))
    lower = Q(1, 4) - Q(comb(63, 2)+2, 4*Y)
    # At a nonwrapping start the largest and smallest candidates differ
    # by less than 2^(m+1) times the block length.
    assert RAW < 2**27 and M-29 > 256
    assert lower - Q(1, 2**256) > Q(24999, 100000) and MAX_SURVIVORS < Y
    # Real-rooted window PGF. Bound the covariance by e^(-1/2) < 0.61.
    assert sum(Q(1, 2)**j/factorial(j) for j in range(5)) > Q(100, 61)
    assert 1-Q(2*M, SIEVE*Y) > Q(4, 5)
    assert Q(5, 8) + Q(1, 2*Y) < Q(626, 1000)
    correction = (1+2*Q(61, 100))/(4*Y) + Q(626, 2000*Y)
    detect = Q(24999998, 100000000)
    assert Q(1, 4)-correction-Q(1, 2**256) > detect
    false = MAX_SURVIVORS*(1-detect)**ROUNDS
    mean = MAX_SURVIVORS/detect + ROUNDS
    variance = MAX_SURVIVORS*(1-detect)/detect**2
    assert mean < CALLS
    overflow = variance/(CALLS-mean)**2
    # Hoeffding for 768 fair or better attempts to obtain 176 words.
    assert 2*(384-2*ROUNDS)**2 > 160*HI*768
    risk = sieve_risk + false + overflow + Q(1, 2**160) + Q(1, 2**256)
    assert risk < Q(3, 1000)
    print("prefix preliminary crowded, rejection", float(crowded), float(lower))
    print("prefix universal rejection, false, mean, overflow",
          *map(float, (Q(1, 4)-correction, false, mean, overflow)))
    print("random bytes cap", 768*2*M//8)
    price("prefix", risk, CALLS)


def classes(h):
    """Period and exact count for all positive generator symbols."""
    primes = GENERATORS[:h]
    return 8*prod(primes), prod((p-1)//2 for p in primes)


def small_mass(stop=LOW):
    # Each interval uses the longest generator prefix with period <= its start.
    mass = Q(0)
    low, h = SIEVE, 0
    while low < stop:
        while h < 70 and classes(h+1)[0] <= 2**low:
            h += 1
        high = stop if h == 70 else min(stop, classes(h+1)[0].bit_length())
        period, count = classes(h)
        mass += count*(Q(high-low, period)*HI + Q(1, 2**low))
        low = high
    return mass


def middle_box(odd, count, bands):
    assert 2**bands < odd < 2**5300
    # Bound the main count per dyadic band and charge all box errors.
    main = 2*Q(count, odd)*(1+Q(1, 2**256))
    assert M-5300 > 256 and M % 2 == 0
    assert bands*count*320*M*M < 2**5500 and M//2 > 5500+256
    return bands*main + Q(1, 2**256)


def generator_risk():
    assert len(GENERATORS) == 512 and GENERATORS[-1] < Y
    period, count = classes(70)
    long_period, long_count = classes(512)
    assert long_period.bit_length() < M-300
    # A bad squarefree divisor is 1 mod 8 and has all generator symbols +1.
    first = 5*count*(Q(M, period)*HI + Q(1, 2**LOW))
    direct = 2**(MID+2)*Q(long_count, long_period) + Q(1, 2**256)
    middle = middle_box(period//8, count, MID)
    # For a fixed complementary divisor the class mod 8 may be forced.
    last = Q(8*count, period)*(1+M*HI+Q(1, 2**(MID-2))) + Q(count, 2**(MID-2))
    exceptional = first + middle + last
    # N = q S B², with q prime and S and B both in the small classes.
    harmonic = small_mass()
    gram = 4*(1+Q(1, 2**36))/((M-3*LOW-3-64)*LO)
    prime_tail = gram*harmonic*(1+Q(1, 2**256))
    square_tail = prime_tail*(1+harmonic)/Y
    cubes = Q(1, 2*Y**2) + Q(1, 2**256)
    smooth = Q(1, 2**65)
    risk = RAW*(exceptional + prime_tail + square_tail + cubes + smooth)
    print("middle block risks for 514 and 72 generators", float(RAW*direct), float(RAW*middle))
    assert RAW*max(direct, middle) < Q(1, 10**7)
    print("reduced generator count, last prime and maximum product bits",
          72, GENERATORS[69], (period//4).bit_length())
    print("small reciprocal mass", float(harmonic), "block risks for large divisor, "
          "prime tail, square tail, cubes, smooth",
          *[float(RAW*x) for x in (exceptional, prime_tail, square_tail, cubes, smooth)])
    return risk


def pairs(sieve_risk, generators):
    if generators:
        blind = generator_risk()
        bias = Q(0)
    else:
        blind = RAW*(blind_cases() + Q(1, 2**66))
        bias = BIAS
    # Allow the nonsquarefree population to have rank one.
    repeated = RAW*(Q(1, Y)+Q(1, 2**256))
    slow = 100_000
    fast_pass = Q(5, 8)+bias
    slow_pass = Q(3, 4)+bias
    false = MAX_SURVIVORS*fast_pass**PAIRS + repeated*slow_pass**PAIRS
    mean = MAX_SURVIVORS/(1-fast_pass) + slow/(1-slow_pass) + PAIRS
    assert LIMIT > mean
    assert 2*(LIMIT-mean)**2 > 128*HI*MAX_SURVIVORS*(PAIRS-1)**2
    risk = sieve_risk + blind + repeated/slow + false + Q(1, 2**128)
    print("blind, false and call mean upper", float(blind), float(false), float(mean))
    price("generator pairs" if generators else "129-bit pairs", risk, LIMIT)


def dense_divisors(bits):
    """Drop the residue at 2 in the density, splitting the two signs of reciprocity."""
    odd = prod(GENERATORS)
    low_words = sum(comb(512, j) for j in range(128))
    count = low_words*prod((p-1)//2 for p in GENERATORS)
    fraction = Q(count, odd)
    assert odd.bit_length() == 5202 and bits > 5202 and fraction < Q(1, 2**102)
    # Union of the two possible sign adjustments modulo 4.
    first = 5*(fraction*M*HI + Q(count, 2**bits))
    middle = middle_box(odd, count, 5201)
    last = fraction*(1+M*HI+Q(1, 2**5199)) + Q(count, 2**5199)
    return 2*(first+middle+last)


def words(sieve_risk):
    bits = 5376
    limit = 1_000_000
    # A large smooth part contains a divisor in (2^(limit-bits),2^limit].
    smooth = 2*inverse_product(bits)**3 / 2**((limit-bits)//bits)
    assert smooth < Q(1, 2**140)
    squares = Q(1, 2**(bits-1)) + Q(1, 2**256)
    symbol_error = dense_divisors(bits)
    free = M-limit-3
    prime = 4*(1+Q(1, 2**36))/((free-64)*LO) * (1+Q(1, 2**256))
    mass = Q(bits, SIEVE) * exp_upper(Q(141, 100)/(SIEVE*LO)+Q(3, 2**13))
    rare_count = RAW*prime*mass
    h = small_mass(bits)
    blind = RAW*prime*(h+(1+h)/Y)
    rare_limit = 100_000
    base_risk = sieve_risk + RAW*(smooth+squares+symbol_error) + blind + rare_count/rare_limit
    print("12-bit dense failure per block", float(RAW*symbol_error), "one large prime mean",
          float(rare_count), "blind risk", float(blind))

    first, second = 320, 7200
    false = MAX_SURVIVORS*Q(29, 32)**first
    false += rare_limit*(Q(15, 16)**first + Q(287, 288)**second)
    first_cap, second_cap = 110_000_000, 40_000_000
    first_mean = MAX_SURVIVORS*Q(32, 3) + (rare_limit+1)*first
    second_mean = rare_limit*288 + second
    for cap, mean, size, length in ((first_cap, first_mean, MAX_SURVIVORS, first),
                                    (second_cap, second_mean, rare_limit, second)):
        assert cap > mean and 2*(cap-mean)**2 > 64*HI*size*(length-1)**2
    print("12-bit false pass", float(false), "mean caps", float(first_mean), second_mean)
    price("12-bit pairs", base_risk+false+Q(2, 2**64), first_cap+second_cap)


if __name__ == "__main__":
    risk = sieve_size()
    prefix(risk)
    pairs(risk, False)
    pairs(risk, True)
    words(risk)
