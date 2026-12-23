"""Finite retry prices. Separate prime-correct root proposals from exact Euler tests."""

from fractions import Fraction as Q
from math import ceil, comb

from binomial_bounds import RATE, UPPER, probability
from cubic_pivot import TV
from cycle_bit import SQUARE_SECONDS
from dyadic import N_BITS
from eta import BOUND, SUPPLY
from probe import YEAR


PAIR_ERROR = Q(1, 2**128)
PROOF = (N_BITS-2+6*BOUND.bit_length()+4)*SQUARE_SECONDS
ROOM = ((YEAR-76)*86400-2*PROOF)/SUPPLY-Q(1, 1000)


def two_primes():
    lower = Q(0)
    for order in range(2, 20):
        count = (order-1)*comb(SUPPLY, order)
        if order % 2:
            lower -= count*UPPER**order
        else:
            lower += count*RATE**order*(1-Q(order**2, 2*(BOUND-order)))
    return lower


def tail(attempts, rate, error, reserve, margin):
    total = sum(attempts)
    mean = second = cumulative = 0
    for j, length in enumerate(attempts):
        mean += length*rate**j
        second += length*(2*cumulative+length)*rate**j
        cumulative += length
    center = min(mean, attempts[0]+Q(attempts[1], 2))
    delta = len(attempts)*error
    variance = SUPPLY*(second-2*center*mean+center**2+total**2*delta)
    variance += 3*SUPPLY**2*total**2*delta
    cap = Q(ceil(100*(mean+margin)), 100)
    slack = SUPPLY*(cap-mean-total*delta)-reserve*total
    assert slack > 0
    return mean, cap, variance/(variance+slack**2)


def prices():
    one, two = probability(), two_primes()
    print("lower supply one, two, available", *map(float, (one, two, ROOM)))
    assert 20*(2*N_BITS+56+128) < 2**34
    print("20 shared word bytes", 20*((2*(N_BITS+28)+128+7)//8))
    # Pairwise differences of translates up to seven are nonzero algebraically.
    # Each corresponding resultant has magnitude < (4 sqrt(m)+8)^9.
    assert 103*9 < N_BITS-1 and N_BITS-1 > 2*132
    rate = Q(1, 3)
    schedules = [[tries]*20 for tries in (3, 4, 6, 8)]
    schedules.append([1, 2, 2, 3, 4, 5, 6, 7]+[8]*12)
    for steps in schedules:
        retention = Q(1)
        for length in steps:
            retention *= 1-Q(1, 4**length)-PAIR_ERROR
        mean, cap, over = tail(steps, rate, TV, 2, Q(1, 100))
        false = SUPPLY*(rate**20+20*TV)
        lower = one*retention+two*retention*(1-retention)-false-over-20*PAIR_ERROR-Q(1, 2**78)
        print("tries, retention, mean, cap, over, false, lower, s/try, minus 3 products",
              steps[0], *map(float, (retention, mean, cap, over, false, lower, ROOM/cap,
                                     ROOM/cap-3*SQUARE_SECONDS)))
    for name, rounds, rate, size in (("exact cubic", 10, Q(7, 64), 3),
                                      ("exact scalar", 16, Q(1, 4), 1),
                                      ("three scalars", 6, Q(1, 64), 3)):
        mean, cap, over = tail([1]*rounds, rate, size*PAIR_ERROR, 1, Q(1, 200))
        false = SUPPLY*(rate**rounds+rounds*size*PAIR_ERROR)
        chance = one-false-over-2*rounds*size*PAIR_ERROR
        print(name, "mean, cap, over, false, lower, s/draw, s/scalar",
              *map(float, (mean, cap, over, false, chance, ROOM/cap, ROOM/cap/size)))
    print("single square chain days and mixed-position cost at recorded rate",
          float((N_BITS-2)*SQUARE_SECONDS/86400), float(ROOM))


if __name__ == "__main__":
    prices()
