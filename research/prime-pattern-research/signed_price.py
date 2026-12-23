"""Conditional prices of checked power certificates on the existing TF28 supply."""

from fractions import Fraction as Q
from math import ceil, log, log1p, prod

from binomial_bounds import RATE, probability
from cubic_pivot import TV
from cubic_short import BITS, LIMIT, TICKETS, X
from cubic_sign_price import PAIR_ERROR, PROOF, ROOM, two_primes
from cycle_bit import SQUARE_SECONDS
from dyadic import N_BITS
from eta import BOUND, SUPPLY
from probe import HI, YEAR
from signed_root import CAPS


HALF = Q(1, 2)
S = Q(BOUND+1, 2*BOUND)
FULL_BYTES = (2*(N_BITS+28)+128+7)//8
SHORT_ERROR = Q(1, 10**16)


def geometric(rate, length):
    mean = sum(rate**j for j in range(length))
    second = sum((2*j+1)*rate**j for j in range(length))
    return mean, second


def joint_moments(caps):
    mean = second = 0
    for length in reversed(caps):
        first, square = geometric(S, length)
        second = square+2*(first-1+S)*mean/3+S*second/3
        mean = first+S*mean/3
    return mean, second


def budget(mean, second, total, delta, reserve, margin):
    cap = Q(ceil(1000*(mean+margin)), 1000)
    variance = SUPPLY*(second-mean**2+total**2*delta)+3*SUPPLY**2*total**2*delta
    slack = SUPPLY*(cap-mean-total*delta)-reserve*total
    assert slack > 0
    return cap, variance/(variance+slack**2)


def joint(one, two, caps):
    total = sum(caps)
    retention = prod(1-Q(1, 4**b)-b*PAIR_ERROR for b in caps)
    mean, second = joint_moments(caps)
    delta = len(caps)*TV+total*PAIR_ERROR
    cap, over = budget(mean, second, total, delta, 2, Q(1, 100))
    false = SUPPLY*((S/3)**len(caps)+delta)
    chance = one*retention+two*retention*(1-retention)-false-over-total*PAIR_ERROR-Q(1, 2**78)
    print("joint prefix, rounds, words, bytes", caps[:8], len(caps), total, total*FULL_BYTES)
    print("retention, mean, cap, over, false, lower, s/try", *map(float, (
        retention, mean, cap, over, false, chance, ROOM/cap)))
    return chance


def scalar(one, name, rate, rounds, error=PAIR_ERROR, extra=0):
    mean, second = geometric(rate, rounds)
    delta = rounds*error
    cap, over = budget(mean, second, rounds, delta, 1, Q(9, 1000))
    false = SUPPLY*(rate**rounds+delta)
    chance = one-over-false-extra-rounds*3*PAIR_ERROR
    print(name, "mean, cap, over, false, lower, s/try", *map(float, (
        mean, cap, over, false, chance, ROOM/cap)))
    assert chance > HALF
    return cap


def short_bound():
    log_f = 4*(N_BITS+28)*HI
    bias = 100*((Q(2, 3)*log_f+2+BITS*HI)*(1 << (BITS//2))+2)/X
    missing = 100*log_f/X
    tv = 4*(bias+missing)+missing+Q(2*13400, TICKETS)
    assert tv < SHORT_ERROR
    assert Q(LIMIT, 13400)-Q(2*LIMIT, TICKETS) > 150
    assert Q((150-32)**2, 300) > 66*HI
    assert Q(LIMIT, 4**64) < Q(1, 2**66)
    print("short even characters, TV", float(tv), "32 draw failure below 2^-65")
    log_a = log_f+4
    error = Q(4, 3)*(1 << (BITS//2))*(log_a/2+5)+2+2*(1 << (BITS//2))*BITS*HI+log_a
    missing = 10*log_a/X
    mixed = 6**4*(5*error/X+missing)+missing+Q(2*1340, TICKETS)
    assert mixed < TV and X//4-error > X//5
    print("joint quadratic/cubic label TV", float(mixed))


def prices():
    one, two = probability(), two_primes()
    print("one, two, nominal seconds, proof days, full word bytes",
          *map(float, (one, two, ROOM, PROOF/86400)), FULL_BYTES)
    square_risk = SUPPLY*8*(Q(1, BOUND**2)+Q(1, 30*BOUND))
    print("additional square-divisibility risk", float(square_risk))
    scalar(one, "signed square or fourth", HALF, 32)
    scalar(one, "short square", HALF, 32, SHORT_ERROR, Q(1, 2**65))
    scalar(one, "fourth squarefree", Q(1, 4), 16, extra=square_risk)
    scalar(one, "actual Euler", Q(1, 4), 16)
    rate = Q(1, 6)*(1+Q(1, BOUND))**2
    cap = scalar(one, "sixth torus", rate, 13)
    scalar(one, "sixth without gcd", Q(1, 6)*(1+Q(11, BOUND))**2, 13)
    short = scalar(one, "short torus", Q(1, 6), 13, TV, Q(1, 2**78))
    print("short after three products", float(ROOM/short-3*SQUARE_SECONDS))
    print("sixth word bytes, after five checks", 13*FULL_BYTES, float(ROOM/cap-5*SQUARE_SECONDS))
    for multiple in (1, 2, 3):
        room = ((YEAR-76)*86400-2*multiple*PROOF)/SUPPLY-Q(1, 1000)
        print("sixth product multiplier, total and net seconds", multiple,
              float(room/cap), float(room/cap-5*multiple*SQUARE_SECONDS))
    for caps in (CAPS, [8]*20, [1, 2, 2, 2]+[8]*16, [1, 2, 2, 2]+[8]*9):
        joint(one, two, caps)
    trials = ceil(log(0.5)/log1p(-float(RATE)))
    cost = 4*(N_BITS-1)*SQUARE_SECONDS
    print("trials, direct years, single quartic days, one per trial years",
          trials, float((trials+1)*PROOF/(YEAR*86400)), float(cost/86400),
          float((trials*cost+2*PROOF)/(YEAR*86400)))
    assert 2*3**18*6 < 2**33
    print("minimum bits of nontrivial sixth exponent", N_BITS-33)


if __name__ == "__main__":
    short_bound()
    prices()
