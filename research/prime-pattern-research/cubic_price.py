"""Conditional price of an input-only cubic parity implementation."""

from fractions import Fraction as Q
from math import comb, expm1, log1p

from binomial_bounds import RATE, UPPER, probability
from cycle_bit import SQUARE_SECONDS
from dyadic import N_BITS
from eta import BOUND, SUPPLY
from probe import YEAR


ANCHORS = 8
ROUNDS = 20
WORDS = ANCHORS+ROUNDS
MAX_CALLS = ANCHORS+3*ROUNDS
CAP = Q(33, 4)
TINY = Q(1, 2**128)


def overrun_bound(ideal_mean, maximum, cap, words, per_word=TINY, extra=0):
    # Bound the joint transcript's distance to the independent reference.
    # E[X_i X_j] and the two first moments together cost at most 3 times this.
    tv = words*per_word
    mean = ideal_mean+maximum*tv
    assert 2*mean < maximum
    variance = SUPPLY*mean*(maximum-mean)+3*maximum**2*tv*SUPPLY**2
    slack = SUPPLY*(cap-mean)-maximum-extra
    assert slack > 0
    return variance/(variance+slack**2)


def errors():
    anchor_miss = (Q(1, 3)+TINY)**ANCHORS+WORDS*TINY
    any_false = SUPPLY*((Q(1, 3)+TINY)**ROUNDS+WORDS*TINY)
    # At two split primes the anchor succeeds often enough to keep expectation below 8.
    alpha = (Q(2, 3)*(1-Q(1, BOUND)))**2
    assert 1/alpha+3/(1-Q(1, 3)-TINY) < 8
    # At three or more, expected challenge cost is smaller than saved anchors per success.
    assert 3/(1-Q(1, 9)-TINY) < Q(ANCHORS-1, 2)
    overrun = overrun_bound(8, MAX_CALLS, CAP, WORDS)
    print("first prime missed, any composite, overrun", float(anchor_miss),
          float(any_false), float(overrun))
    assert anchor_miss < Q(153, 10**6) and any_false < Q(223, 100000)
    assert overrun < Q(2, 1000)
    return anchor_miss+any_false+overrun


def retained_lower(error=TINY):
    """Four-moment supply bound after one shared, nearly uniform anchor."""
    lower = Q(0)
    for order in range(1, 5):
        placements = comb(SUPPLY, order)
        if order % 2:
            loss = Q(order**2, 2*(BOUND-order)) if order > 1 else 0
            joint = (Q(2, 3)-error)**order-error
            lower += placements*RATE**order*(1-loss)*joint
        else:
            lower -= placements*UPPER**order*(Q(2, 3)**order+error)
    return lower


def one_anchor():
    lower = retained_lower()
    expected = 1+Q(4, 9)*(Q(8, 3)+TINY)/(Q(2, 3)-TINY)
    overrun = overrun_bound(expected, 1+3*ROUNDS, 3, ROUNDS+1)
    risk = overrun+SUPPLY*((Q(1, 3)+TINY)**ROUNDS+(ROUNDS+1)*TINY)
    assert lower-risk > Q(53, 100)
    bits = 4*(N_BITS+28)+128
    challenges = 2*(N_BITS+28)+128
    print("one anchor bytes, expected calls ceiling, overrun, lower, adjusted",
          (bits+7)//8+ROUNDS*((challenges+7)//8), float(expected),
          float(overrun), float(lower), float(lower-risk))
    for half in (0, Q(1, 4), Q(1, 2), 1):
        chance = sum(-expm1(SUPPLY*log1p(-float(RATE*Q(2, 3)*(1+sign*half))))
                     for sign in (-1, 1))/2
        print("one anchor common half-width, independent scenario, charged",
              float(half), chance, chance-float(risk))


def prices():
    risk = errors()
    probability_lower = probability()
    print("moment bound, conditional lower with short run, total error",
          float(probability_lower), float(probability_lower-risk), float(risk))
    assert probability_lower-risk > Q(68, 100)
    for count in (1, 2):
        bits = N_BITS+128 if count == 1 else 2*(N_BITS+28)+128
        print("shared bits each, total bytes with word padding", bits, WORDS*((bits+7)//8))
    full = (N_BITS-2+6*BOUND.bit_length()+4)*SQUARE_SECONDS
    trace = (83_065_262-2)*SQUARE_SECONDS
    for ratio in (1, 2, 3):
        for check in (full, trace):
            available = (YEAR-76)*86400-ratio*(full+check)
            print("rate multiple, replay days, call limits worst and capped, "
                  "capped after three products, single anchor after three products",
                  ratio, float(ratio*check/86400),
                  float(available/(SUPPLY*MAX_CALLS)), float(available/(SUPPLY*CAP)),
                  float(available/(SUPPLY*CAP)-3*ratio*SQUARE_SECONDS),
                  float(available/(3*SUPPLY)-3*ratio*SQUARE_SECONDS))
    print("call caps, worst and short", MAX_CALLS*SUPPLY, int(CAP*SUPPLY))


if __name__ == "__main__":
    prices()
    one_anchor()

