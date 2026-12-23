"""Finite probability inequalities and cost scenarios for the one-layer block."""

from fractions import Fraction as Q
from math import ceil, factorial, isqrt, log, log1p, pi, prod, sqrt

import numpy as np

from cf_sieve import prime_quotients
from cycle_bit import SQUARE_SECONDS
from probe import EULER, HI, LO, check_constants
from quadratic_schedule import FALSE, exchangeable_bounds, moduli, parity_bound
from quadratic_theta_block import B, LIVE, M as N
from structure import primes_through

M = 2*N//3+2
L_BITS = 25_000_000
U_BITS = N-M-31
V_BITS = N-M//2-L_BITS-56
RISK = Q(1, 5000)


def prime_segments(bits):
    """Yield the odd primes in short segments through 2**bits."""
    bound = 1 << bits
    base = primes_through(isqrt(bound))[1:]
    for left in range(1, bound, 2**19):
        right = min(left+2**19, bound+1)
        flags = np.ones((right-left)//2, dtype=bool)
        if left == 1:
            flags[0] = False
        for p in base:
            if p*p >= right:
                break
            start = max(p*p, left+(-left) % p)
            if start % 2 == 0:
                start += p
            flags[(start-left)//2::p] = False
        yield left+2*np.flatnonzero(flags)


def prime_census(bits):
    """Count split primes and bound their product by charging full bits per dyadic band."""
    bound = 1 << bits
    total = split_count = weight = 0
    log_wheel = log_product = log_tail = 0.0
    for primes in prime_segments(bits):
        split = (primes % 8 == 1) | (primes % 8 == 7)
        selected = primes[split]
        total += len(primes)
        split_count += len(selected)
        log_wheel += np.log2(selected).sum()
        weight += int(np.searchsorted(1 << np.arange(1, bits+1), selected).sum())+len(selected)
        log_product -= np.log1p(-1.0/primes).sum()
        log_tail += np.log1p(np.where(split, 1.0, -1.0)/primes).sum()
    counts, _ = prime_quotients(bits)
    assert total == counts[bound]-1
    if bits == 25:
        assert weight < L_BITS
    print("Bits, odd count, split count, charged bits, estimated log2 L",
          bits, total, split_count, weight, float(log_wheel))
    character_value = log(1+sqrt(2))/sqrt(2)
    tail = pi*pi/(8*character_value)*np.exp(log_tail)
    return float(2*np.exp(log_product)), float(tail)


def geometry():
    check_constants()
    assert M % 2 == 0 and 3*M == 2*N+6
    assert 2*LIVE < B and 10**16*99_999_999 < 3010299956639811*(2*N-27)
    # Bound sqrt(2)*Z/X from above and below without rounding Z_0.
    low, high = Q(3, 4), Q(3, 4)+Q(1, 2**30)
    step = low/(2*LIVE)
    assert low**2-(step+Q(3, 2**56))**2*(2*LIVE-1)**2 > Q(1, 2**27)
    assert high < step*(2*LIVE+1)
    assert U_BITS-49_323_715 > 100 and V_BITS > U_BITS
    assert 1000*(U_BITS+V_BITS) > 849*N
    assert EULER*25*HI*(1+1/(2*(25*LO)**2)) < 32
    # For each accepted A, the number of prime divisors is at most n/25.
    rejected = Q(N, 25)*(Q(1, B)+Q(1, 2**100))
    assert rejected < Q(1, 5)
    assert Q(1, 16)*(1-Q(1, 2**100))*(1-rejected) > Q(1, 21)
    assert Q(20, 21)**2048 < Q(1, 2**136)
    print("n, m, U bits, V bits, accepted pairs lower exponent, shared-factor rejection",
          N, M, U_BITS, V_BITS, U_BITS+V_BITS-5, float(rejected))


def false_pass():
    # Product at B after removing just the small inert primes.
    inert = prod(Q(p-1, p) for p in primes_through(4096) if p % 8 in (3, 5))
    wheel = (16*inert)**2
    assert wheel < 20
    y_bits, order = 200_000, 128
    harmonic = Q(7, 15)*y_bits*LO
    split_survival = Q(5, 2)*wheel/harmonic
    mertens = EULER*y_bits*HI*(1+1/(2*(y_bits*LO)**2))
    assert mertens < sum(Q(13**i, factorial(i)) for i in range(40))
    tail = Q(26**(order+1), factorial(order+1))
    assert tail < Q(1, 2**100)
    # At most (order+1)Y^order subsets, each relative box error <=3*2^200 Y^order/U.
    assert 2*order*y_bits+200+10-U_BITS < -1_000_000
    assert Q(1, 2**100)*16 < Q(1, 2**90)
    # In each split progression mod 8 use one endpoint and a decreasing integral.
    mass = Q(4, B**2-1)+Q(1, 2*(B-1))
    assert mass/(1-mass) < Q(502, 1000*B)
    omit_w = Q(B, B-1)**8
    conditional = Q(5, 4)/(1-Q(1, 2**100))
    small = LIVE*conditional*(omit_w*split_survival+tail+Q(1, 2**90))*mass/(1-mass)
    # For w from 2^100 to X^.8, 2^omega(w) <= w^.04.
    assert Q(832, 1000) < Q(849, 1000)
    assert (Q(849, 1000)-Q(832, 1000))*N > 2_800_000
    assert (Q(849, 1000)-Q(32, 1000)-Q(2, 3))*N > 20_000_000
    middle = 21*LIVE*(Q(5, 2**96)+Q(1, 2**150))
    # For w > X^.8 there are at most 2*X^.04 primitive ideal allocations.
    assert (Q(849, 1000)-Q(2, 5)-Q(1, 3)-Q(1, 25))*N > 12_000_000
    large = Q(1, 2**150)
    assert small+middle+large < RISK
    print("Split product cap, sieve survival, Bonferroni tail, small/middle block charges",
          float(wheel), float(split_survival), float(tail), float(small), float(middle))


def cost(wheel, tail):
    sample, calls, _, sample_bounds = exchangeable_bounds(RISK)
    weights = moduli(113)
    collision = Q((LIVE**1000).bit_length(), sum(weights.values()))
    global_lower = min(parity_bound(collision))+FALSE-RISK
    sample_lower = min(sample_bounds)
    assert min(global_lower, sample_lower) > Q(1, 2)
    print("Two moment and exchangeable lower bounds", float(global_lower), float(sample_lower))
    rate = wheel*tail/(2*N*log(2))
    tests = ceil(log(.5)/log1p(-rate))
    print("Inverse product, tail, rate, mean, tests", wheel, tail, rate, rate*LIVE, tests)
    reserve = 75*86400+Q(LIVE, 1000)
    for doubling in (0, Q(1, 1000), SQUARE_SECONDS):
        path = (2*N-2)*SQUARE_SECONDS+(2*N-M-1)*doubling
        room = 365*86400-reserve-2*path
        years = (reserve+(tests+1)*path)/(365*86400)
        print("Extra seconds/double, proof days, direct years, selection days, days/call (129/32),"
              " seconds/slot (full/sample)", float(doubling), float(path/86400), float(years),
              float(room/86400), float(room/(129*86400)), float(room/(calls*86400)),
              float(room/LIVE), float(room/sample))


if __name__ == "__main__":
    geometry()
    false_pass()
    cost(*prime_census(25))
