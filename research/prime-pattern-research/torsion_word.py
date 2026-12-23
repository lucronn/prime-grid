"""A 32-bit Dickson index, wider digit spacing and a two-sided contamination bound."""

from fractions import Fraction as F
from math import comb, factorial, isqrt
from random import Random
from time import perf_counter

from probe import HI, LO, YEAR
from structure import primes_through
from summatory_price import DRAW, HALF, PRIMORIAL_BITS
from torsion_image import count_support, decode_collision, synthetic
from word_sigma import BLOCK, HIGH_BITS, LOW_BITS, PROOF, RATE, S


Q = 2**32-5
SIZE = 2**24
WIDTH = 16
CAPACITY = 20
FREE = LOW_BITS-S-PRIMORIAL_BITS-WIDTH*32-24-1


def exp_lower(x):
    return sum(x**k/factorial(k) for k in range(64))


def risk():
    assert all(Q % p for p in primes_through(isqrt(Q)))
    assert FREE > 170_800_000 and FREE > HALF+200
    # Small p <= 64q, then partial summation of Brun--Titchmarsh through T.
    near = sum(F(1, 2*j*Q-1) for j in range(1, 33))
    assert exp_lower(F(1714, 100)) > F(HALF, 6)
    short = near+F(2, Q-1)*(F(1714, 100)+1/((HALF-32)*LO))+DRAW
    # Only the ratio to the full primorial density is needed.
    density_floor = F(31, 1000)
    assert exp_lower(F(7, 2))*density_floor > 1
    sieve_error = F(7, 2)**21/factorial(21)+F(1, 2**49)
    assert sum(BLOCK**i for i in range(21)) < 2**501
    assert sieve_error < F(1, 10**8)
    assert exp_lower(F(36, 10)) > F(FREE, FREE-HALF)
    # The variation of the length of a cofactor progression is at most one.
    lift = (1+DRAW)*F(2*Q, Q-1)
    tiny = (1+550*HI)/((Q-1)*(FREE-582)*LO*density_floor)
    integral = F(36, 10)+1/((FREE-582)*LO)
    large = lift*(tiny+(1+sieve_error/density_floor)*integral/Q)
    loss = 2*SIZE*(short+large)
    print("free, small and large costs per sign times q, total loss",
          FREE, float(short*Q), float(large*Q), float(loss))
    assert loss < F(39, 100)
    return loss


def price():
    loss = risk()
    upper = RATE*HIGH_BITS/LOW_BITS*Q/(Q-1)
    hit = 0
    for j in range(1, 21):
        if j % 2:
            gap = F(j*j, 2*(BLOCK-j)) if j > 1 else 0
            hit += comb(SIZE, j)*RATE**j*(1-gap)
        else:
            hit -= comb(SIZE, j)*upper**j
    overflow = comb(SIZE, 20)*upper**20/21
    success = hit-overflow-loss-DRAW
    assert success > F(1, 2)
    print("at least one, overflow, adjusted", float(hit), float(overflow), float(success))
    room = (YEAR-76)*86400-F(BLOCK, 1000)-2*PROOF
    unit = PROOF/(2*HIGH_BITS-S+4)
    print("seconds/slot, 62 large products days, remaining days, input index bytes",
          float(room/SIZE), float(62*SIZE*unit/86400),
          float((room-62*SIZE*unit)/86400), (HIGH_BITS*SIZE+7)//8)


def check():
    radix = Q**WIDTH
    modulus = Q*radix**(CAPACITY+1)
    assert all(comb(CAPACITY, j)*SIZE**j < radix for j in range(CAPACITY+1))
    fermat = (pow(2, Q-1, Q*Q)-1)//Q
    assert (2*(Q-1)-fermat) % Q
    rng = Random(20261217)
    start = 1+Q*rng.randrange(modulus//Q)
    step = radix*rng.randrange(1, modulus//radix)
    rows = [(), (SIZE,), (1, SIZE), tuple(range(1, 21)),
            tuple(range(SIZE-19, SIZE+1)), tuple(sorted(rng.sample(range(1, SIZE+1), 20))),
            tuple(range(1, 22))]
    elapsed = 0
    for row in rows:
        count, product = synthetic(row, start, step, Q, modulus)
        assert count_support(count*pow(product, -1, Q*Q), Q) == len(row)
        before = perf_counter()
        decoded = decode_collision(count, product, start, step, Q, SIZE, CAPACITY, WIDTH)
        elapsed += perf_counter()-before
        assert decoded == (row if len(row) <= CAPACITY else ())
    print("Fermat quotient, supports, bytes, decode seconds", fermat, len(rows),
          (modulus.bit_length()+7)//8, elapsed)


if __name__ == "__main__":
    price()
    check()
