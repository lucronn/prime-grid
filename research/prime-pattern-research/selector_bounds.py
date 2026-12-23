"""Rational finite bounds for the TF25 observation tests in selector_sieve.md."""

from fractions import Fraction as F
from math import ceil, floor

from probe import EULER, HI, LO, YEAR, exp_upper, log_error
from summatory_price import PRIMORIAL_BITS
from torsion_word import exp_lower
from word_sigma import BLOCK, DEPTH, HIGH_BITS, J, LOW_BITS, PROOF, RATE, S, TAKE
from zero_price import FREE, TAIL, allocation


HALF = 85_000_000
DENSITY = F(31, 1000)


def reciprocal_gain(a, z):
    """Upper bound for 1/G in the truncated Ramanujan series."""
    if a == DEPTH:
        return 1/(DENSITY*z*LO)
    assert a >= 84
    return EULER*a*exp_upper(log_error(a))/z


def band_exponent(b, a, left, right):
    # Band 2^b < q <= 2^(b+1). Include both large-sieve constants.
    return (1-F(a-2, a)*b + max(0, b+1-left//2) + max(0, b+1-right//2))


def spectral(a, z, left=HALF, right=HALF):
    assert 25 <= a < z and left <= right and 2*z < HIGH_BITS
    # All q<=2^(left//2) together cost at most 2*(1+2^-a) times 2^-a.
    # On the remaining bands the exponent is convex. Use both endpoints.
    if 2*z > left//2:
        worst = max(band_exponent(b, a, left, right) for b in (left//2, 2*z-1))
        assert worst+(2*z).bit_length() <= -a-2
    assert 2*(1+F(1, 2**25))+F(1, 4) < 3
    return reciprocal_gain(a, z)


def grids():
    assert FREE-PRIMORIAL_BITS-1 > 2*HALF+512
    physical = (HIGH_BITS-1)//2
    odd_cost = PRIMORIAL_BITS+J.bit_length()
    for cut, left, right in ((physical, 4_700_000, 116_700_000),
                             (S+DEPTH+110_000_000, 60_000_000, 60_000_000)):
        low_room = cut-S-DEPTH-odd_cost
        high_room = LOW_BITS-cut-odd_cost
        assert low_room-left > 512 and high_room-right > 512
        print("raw cut, low and high margin bits", cut, low_room-left, high_room-right)
    for a, z in ((25, 21), (25, 39), (84, 40), (10_000, 40), (1_000_000, 21),
                 (1_000_000, 40), (1_500_000, 40), (2_000_000, 40), (5_000_000, 39),
                 (10_000_000, 37)):
        base = spectral(a, z*10**6)
        communication = max(0, 2*a-200)
        error = 3*F(1, 2**min(a, 100))
        upper = base*(1+error)+TAIL
        print("a, z, public bits, one, five, seven, vs modeled uniform", a, z*10**6,
              communication, float(upper), float(min(1, 5*upper)), float(min(1, 7*upper)),
              float(upper/RATE))
    for a, z, left, right in ((1_100_000, 29, 4_700_000, 116_700_000),
                              (1_500_000, 29, 4_700_000, 116_700_000),
                              (2_300_000, 29, 4_700_000, 116_700_000),
                              (1_500_000, 28, 60_000_000, 60_000_000)):
        cap = spectral(a, z*10**6, left, right)*(1+F(3, 2**100))+TAIL
        print("physical widths, public bits, one, five, seven", left, right, 2*a-200,
              float(cap), float(5*cap), float(7*cap))
    # Rank up to 2^10 on each of the seven million selection indicators.
    base = spectral(25, 39*10**6)
    assert TAKE*2**10 < 85_000**2
    per_test = base*(1+F(3*85_000, 2**25))+TAIL
    assert per_test < 10*RATE
    tests = ceil((F(1, 2)-TAIL)/per_test)
    print("low rank, cap, ratio, tests, T4-years through replay", float(per_test),
          float(per_test/RATE), tests, float((tests+1)*PROOF/(86400*YEAR)))


def scattered():
    for attempts in (1, 5):
        h = floor(4*attempts/(DENSITY*LO))+1
        chance = 2*attempts/(DENSITY*LO*h)+TAIL
        assert chance < F(1, 2)
        print("contiguous: proposals, gap, cap", attempts, h, float(chance))
    for fraction, a, z in ((F(1, 4), 256, 21_000_000), (F(49, 100), 4096, 500_000)):
        # Partition into complete windows. Any leftover fits below one window.
        windows = (2*HALF)//(4*z)
        assert windows >= 2
        read = fraction*F(windows+1, windows)
        decay = 1-F(2, a)-2*read
        assert decay > 0
        # 2^(1+2*read) < 4. Sum 2^(-decay*b), using 1-exp(-x)>=x/(1+x).
        error = 4*F(1, 2**floor(decay*a))*(1+1/(decay*LO))
        cap = 5*reciprocal_gain(a, z)*(1+error)+TAIL
        assert cap < F(1, 2)
        print("read fraction, windows, read cap, spectral error, five",
              float(fraction), windows, float(read), float(error), float(cap))


def transition_error(bits, gap, windows, penalty_bits=0):
    # cos(pi/2^(g+1)) <= exp(-pi^2/2^(2g+3)); use pi > 3.1415.
    exponent = F(31415, 10000)**2*windows/2**(2*gap+3)
    # Split into whole powers of two and a residual via exp(-r)<=1/(1+r).
    power = floor(exponent/HI)
    residual = exponent-power*HI
    term = 2*bits*(2**gap-1)*F(1, 2**power)/(1+residual)
    assert term < 1
    return 2**(1+penalty_bits)*term/(1-term)


def folding():
    bits, gap, windows = 1024, 6, 80_000
    assert windows*(2*bits+gap) <= 2*HALF
    error = transition_error(bits, gap, windows)
    bound = 10*(1+error)/(DENSITY*bits*LO)+TAIL
    assert bound < F(46, 100)
    print("six-bit spacing, mass, five", float(error), float(bound))
    # A folded word has one factor cos(pi/8) per transition, no bucketing loss.
    for bits, penalty in ((100_000, 0), (50_000, 48)):
        windows = (HALF-1)//(2*bits)
        error = transition_error(bits, 2, windows, penalty)
        bound = 10*(1+error)/(DENSITY*bits*LO)+TAIL
        assert bound < F(1, 100)
        print("fold bits, windows, fiber log, mass, five",
              bits, windows, 2*penalty, float(error), float(bound))
    q = (1 << 61)-1
    value = 4
    for _ in range(59):
        value = (value*value-2) % q
    assert value == 0 and q > BLOCK
    spread = (2*HALF-1)//61+1
    assert F(5*spread, q*q) < F(1, 2**98)
    print("sparse resonance q, count", q, spread)


def physical_ranks():
    for k, count, comparison, a in ((5, 21_400, 129, 1_500_000),
                                     (7, 24_500, 78, 1_100_000)):
        coefficient = F(1)
        head = coefficient
        for j in range(1, k):
            coefficient *= 3+F(count*(count+1), j*(TAKE-k))
            head += coefficient
        rate = F(count**2, TAKE)
        power = 2*(k-1)
        assert rate > power
        tail = 1+power/(rate-power+1)
        assert head**2*tail*2**52 < exp_lower(rate/16)**16
        degree = count-1
        rank_bits = degree*((3*(TAKE*(1 << comparison)+degree)+degree-1)//degree).bit_length()
        assert rank_bits+TAKE.bit_length()+10 <= 2*a-200
        base = spectral(a, 29_000_000, 4_700_000, 116_700_000)
        upper = base*(k+F(2*TAKE, 2**26)+F(1, 2**90))+TAIL
        assert upper < F(1, 2)
        print("physical k, comparison bits, rank bits, head, tail, cap",
              k, comparison, rank_bits, float(head), float(tail), float(upper))


def top_rank():
    # Packing by sampling columns. At log2(M)/d=64 the trace bound is
    # already below M; the exponential increases faster thereafter.
    assert F(11, 4)*(2*64*HI+1+F(1, 2**56)) < 2**8
    assert 64*15 == 960
    for k, count, comparison, a, z, direct in (
            (1, 20_000, 960, 10_000_000, 37_000_000, False),
            (5, 36_000, 96, 2_000_000, 40_000_000, False),
            (7, 43_000, 56, 1_500_000, 40_000_000, False),
            (5, 28_000, 132, 2_000_000, 40_000_000, True),
            (7, 30_500, 88, 1_500_000, 40_000_000, True)):
        if direct:
            degree = count-1
            factor = 3+F(count*(count+1), TAKE-k)
            assert count**2 > 2*(k-1)*TAKE
            assert k*k*TAKE*factor**(2*k-2)*2**74 < exp_lower(F(count**2, 16*TAKE))**16
        else:
            degree = count+k-2
            assert F(count**2, 2*(TAKE+count)) > (37+(k*TAKE**(k-1)).bit_length())*HI
        # rank <= binomial(R+degree, degree) <= (3(R+degree)/degree)^degree
        inputs = TAKE*(1 << comparison)
        rank_bits = degree*((3*(inputs+degree)+degree-1)//degree).bit_length()
        assert rank_bits+TAKE.bit_length()+10 <= 2*a-200
        delta = F(1, 2**37)
        base = spectral(a, z)
        chance = base*(k+2*TAKE*delta+F(1, 2**90))+TAIL
        assert chance < F(1, 2)
        print("top k, comparison bits, degree, output rank bits, cap",
              k, comparison, degree, rank_bits, float(chance))
        # Round ordered rows or project directions onto angular sectors.
        # Two endpoints of a half-circle meet at most two mixed bins.
        for name, pair_error in (("ordered", F(1, 2**56)),
                                 ("angular", F(2, 2**56-2))):
            changed = TAKE*(TAKE-1)*pair_error
            robust = chance+(1+base)*changed
            assert robust < F(1, 2)
            print(name, "expected changed slots, robust cap", float(changed), float(robust))
    print("path days, affordable attempts with reserves, if overhead free",
          float(PROOF/86400), max(k for k in range(1, 10) if allocation(k) >= 0),
          int(YEAR*86400//PROOF)-1)


if __name__ == "__main__":
    grids()
    scattered()
    folding()
    top_rank()
    physical_ranks()

