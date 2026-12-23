"""TF26 bounds on a proper prime-power match and full campaign costs."""

from fractions import Fraction as Q
from math import ceil, comb, expm1, factorial, log, log1p

from cf_sieve import PRIMORIAL
from cycle_bit import RAW, SIEVE, SQUARE_SECONDS
from probe import HI, LO, M, YEAR


def lower_exp(x, terms):
    return sum(x**i/factorial(i) for i in range(terms))


def coefficient(s):
    """Bound probability of joint sieve survival and any false class-one match."""
    assert 29 <= s <= 40
    r = 1 << s
    span = M-s
    cutoff = 4096
    assert 64*SIEVE+2 <= 1670 and 1670+s+2048 < cutoff
    assert lower_exp(Q(3), 10) > Q(1000, 62)
    density = Q(1, 16)+Q(3**65, factorial(65))
    log_m = Q(1892808, 100000)
    log_ratio = Q(1823491, 100000)
    assert lower_exp(log_m, 80) > M
    assert lower_exp(log_ratio, 80) > Q(M-cutoff-2, 2)
    # All the following bounds are multiplied by R.
    small = density*(Q(r, r-1)+Q(r, 2*r-1)+4*log_m+4/(span*LO))
    boundary = 20/(span*LO)+Q(4*cutoff, span-cutoff)
    short = 4*(1+cutoff*HI)/((M-cutoff-2)*LO)
    bulk = density*(4*log_ratio+4*HI+Q(15, 4))
    # p^2: p=-1 mod R/2, and p^4 or higher: p>Y and p<sqrt(D).
    squares = Q(2*r, (r//2-1)**2)
    higher = Q(r, 3*2**(3*SIEVE))
    # Bonferroni discrepancies, boundary rounding and power count remainders.
    assert M//4 > 4096 and 2**(M.bit_length()-1) > 4*cutoff
    total = small+boundary+short+bulk+squares+higher+Q(1, 2**100)
    assert total < Q(9793, 1000)
    return total


def selection_checks():
    for c in (1, 2, 3, 4, 5, 6, 7, 8):
        for bad in range(513):
            for good in (1, 2, 3, 8):
                missed = Q(comb(bad, c), comb(bad+good, c)) if bad >= c else 0
                assert missed <= max(0, 1-Q(c, bad+1)) <= Q(bad, 4*c-2)
            if bad in (2*c-2, 2*c-1):
                assert 1-Q(c, bad+1) == Q(bad, 4*c-2)
    print("selection checks", 8*513*4)


def campaign(s, attempts=1, blocks=1):
    count = RAW*blocks
    low = 6_100_000*blocks
    high = 6_350_000*blocks
    assert PRIMORIAL+256 < M-2 and count < 2**28
    supply = Q(count, 16*(100_000*blocks)**2)
    # Witness exhaustion, plus total variation, endpoint and wrap exceptions.
    logistics = supply+Q(count, 2**128)+Q(1, 2**250)
    expectation = coefficient(s)*count/2**s
    loss = expectation/(4*attempts-2)
    rate = Q(178, 100)*SIEVE/(2*M)
    hit = 1-1/lower_exp(low*rate, 20)
    assert hit-logistics-loss > Q(1, 2)
    if attempts == 1:
        assert hit-logistics-expectation > Q(1, 2)
    proof = (3*M+4)*SQUARE_SECONDS
    replay = (4*M+4)*SQUARE_SECONDS
    if s == 34:
        trials = ceil(log(0.5)/log1p(-float(rate)))
        median = (trials*proof+replay)/(YEAR*86400)
        print("trials, uniform years, proof and replay days",
              trials, float(median), float(proof/86400), float(replay/86400))
    path_seconds = attempts*proof+replay
    budgets = [float(((YEAR-76)*86400-ratio*path_seconds)/high) for ratio in (1, 2, 3)]
    print("s, attempts, raw, coefficient, Ebad, union floor, random floor, seconds",
          s, attempts, count, float(coefficient(s)), float(expectation),
          float(hit-logistics-expectation), float(hit-logistics-loss), budgets)
    if s in (29, 30, 34):
        for half in (Q(1, 2), 1):
            mixed = sum(-expm1(low*log1p(-float(rate*(1+sign*half))))
                        for sign in (-1, 1))/2
            print("rate width, sensitivity after losses", float(half), mixed-float(logistics+loss))


if __name__ == "__main__":
    selection_checks()
    for bits in (34, 35, 36, 40):
        campaign(bits)
    campaign(30, 4)
    campaign(29, 4, 2)
