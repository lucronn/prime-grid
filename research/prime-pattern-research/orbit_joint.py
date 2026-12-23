"""Joint prime-fraction bounds after short character words and large gcd menus."""

from fractions import Fraction as Q
from math import factorial

from orbit_transcript import (MILLION, correlations, exp_below, grouped, inverse_two,
                              large_prime, local_check, pack)
from probe import HI, LO, M, check_constants, inverse_product


# (log2 z, rank limit, raw relative accuracy in bits) for each archived path family.
CASES = {
    "direct m": (40*MILLION, MILLION, 194),
    "direct 1.9m": (3*MILLION, MILLION, 194),
    "eight": (3*MILLION, 8, 150),
    "quarter": (2*MILLION, 23, 84),
}
BITS = (125, 4096, 8192, 32768)
TF_HIGH = Q(1, 16)


def primorial():
    # T(x) uses the logarithms of factorials at floor(x/d).
    weights = {1: 1, 2: -1, 3: -1, 5: -1, 30: 1}
    assert sum(Q(c, d) for d, c in weights.items()) == 0
    for i in range(30):
        w = sum(c*(i//d) for d, c in weights.items())
        assert w in (0, 1)
        if 1 <= i <= 5:
            assert w == 1
    # The linear coefficient C in base two satisfies 2^(30 C)=2^15*3^10*5^6/30.
    assert 2**15*3**10*5**6 < 30*2**40
    # Strict slack below 4/3 for the rounding errors.
    assert (2**15*3**10*5**6)**10 < 30**10*2**399
    x = 2**30
    assert 6**12 > x and 1+2*30*HI < 64*LO
    bound = Q(399, 300)*Q(6, 5)*x + 12*5*64
    assert bound < Q(8, 5)*x
    print("log2 primorial through 2^30, upper", float(bound))
    return bound


def uniform_period(depth, period_min, period_max, exponent, length, saving):
    """Take T=R. The CRT shifts have zero distribution error."""
    least = min(length-period_max, int(period_min*exponent))
    assert least <= period_min
    assert 6**5 < 2**13 and 5*(least-1) >= (5*saving+13)*2**depth


def improve_quarter():
    length, step, shifts = 162_032_401, 146*MILLION, 16*MILLION
    total = 1911*MILLION
    saving = 118
    large_prime(15, 125*MILLION, 8*MILLION, shifts, length, saving)
    pack(total-8*MILLION, step, 8*MILLION, 14)
    local_check(14, 1000, 12, 25)
    uniform_period(14, 8*MILLION, shifts, Q(12, 25), length, saving)
    primorial_high = primorial()
    for depth, threshold, cap, small, power in (
            (12, 27, 1750*MILLION, 2*2**27+27, 19),
            (13, 30, total, primorial_high, 16)):
        log_min = 300*MILLION if depth == 12 else 1750*MILLION
        start = 15_990_000
        assert log_min-8*MILLION-small > start and start+1000 <= shifts
        pack(cap-start, step, 1000, depth)
        local_check(depth, threshold, 1, power)
        uniform_period(depth, start, start+1000, Q(1, power), length, saving)
    level, rank, accuracy = CASES["quarter"]
    grouped(length, step, shifts, total, level, rank, Q(34, 1000), saving, accuracy)


def joint(bits, level, rank, accuracy):
    """All frequencies are normalized by K*2^(-rank), before cell division."""
    assert 125 <= bits <= 32768
    depth = bits+1
    # The smallest odd primes through 2^depth outweigh A together with TF26 and W.
    assert 2**depth-depth-2-depth*2**((depth+1)//2) > 2**bits+2**32
    assert 2*2**26+26+1911*MILLION < 2**32
    joint_floor = 1/inverse_product(depth)
    mass = Q(36, 5)
    assert exp_below(mass) > TF_HIGH/joint_floor
    # Truncate up to 32 primes at a time. The first tail still has cell frequencies.
    width = (2*level)//32
    assert width-bits > 1000
    assert min(2*level, M-2)-bits-rank > 1001
    small_error = mass**32/factorial(32)
    signed_error = inverse_two(accuracy)*sum(mass**i/factorial(i) for i in range(33))
    assert small_error < Q(1, 10**7)
    floor = joint_floor-TF_HIGH*(small_error+signed_error)-inverse_two(990)
    assert floor > Q(1, 25000)
    ell = 1+level*HI
    harmonic = ell**2+(ell**3-1)/3
    # Selberg square applied to the unnormalized sign cell, then divide once.
    numerator = 2/(level*LO)+TF_HIGH*inverse_two(accuracy)*harmonic
    gain = TF_HIGH*(1+inverse_two(accuracy))/floor
    # Union bound over 2^40 proposals. Lower bound each sign cell by K*2^(-rank-6).
    assert M-2-rank-6-bits-40 > 165_000_000
    success = 15*numerator/floor+inverse_two(990)
    return gain, success


def bounds():
    for bits in BITS:
        for name, case in CASES.items():
            gain, result = joint(bits, *case)
            print("menu bits, path, cell lift, success in 15", bits, name, float(gain), float(result))
            assert result < Q(44, 100)
            if bits == 125:
                assert gain < 5


if __name__ == "__main__":
    check_constants()
    improve_quarter()
    bounds()
    correlations(full_period=True)

