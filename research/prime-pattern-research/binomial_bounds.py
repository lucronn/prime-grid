"""Rational probability and timing bounds for shared signed binomial probes."""

from fractions import Fraction as Q
from math import comb, expm1, log1p

from cycle_bit import SQUARE_SECONDS
from dyadic import N_BITS
from eta import BOUND, SUPPLY
from probe import YEAR


D = (N_BITS+28+1)//2
WINDOW = 740
RATE = Q(17_810_724*28, 10**7*(N_BITS+28))
UPPER = Q(17_810_724*28, 10**7*N_BITS)


def gap(h, p_inverse, block_fraction):
    """Upper bound allowing the final index block to be only partially filled."""
    return (Q(1, h)+block_fraction
            + (p_inverse+block_fraction)*Q((h-1)*(h-2), 6))


def fixed_top():
    assert D == 166096418 and 2*D >= N_BITS+28
    assert D+32768 < N_BITS-1
    # For p in [B,2^D], (p-B)(2^D-p)>=0 bounds 1/p + p/(B*2^D).
    eta = Q(1, BOUND)
    delta = gap(WINDOW, eta, eta)
    assert delta < Q(21, 10000) and SUPPLY*delta**4 < Q(2, 10000)
    print("exact-component bound with both endpoints", float(delta), float(SUPPLY*delta**4))
    for h in (WINDOW, 930):
        # 2^-1000 safely bounds the negligible 2^-D, even for the 1024-bit cap.
        delta = eta+Q(1, h)+(eta+Q(1, 1 << 1000))*Q((h-1)*(h-2), 6)
        print("p-block h, one, three, four", h, float(delta), float(SUPPLY*delta**3),
              float(SUPPLY*delta**4))
    print("smaller-factor caps and uniform prefix bits", [(b, b+28)
          for b in (1024, 65536, 2**24, D)])
    return delta


def random_top(bits, threshold, digits, h_bits):
    """One random multiplier and one index, shared across the fixed mask."""
    slack = bits-threshold*digits
    assert slack >= 0
    small = (1+Q(1, 1 << slack))**2*(Q(BOUND+1, 2*BOUND))**digits
    big = Q(1, 1 << threshold)
    large = big+gap(1 << h_bits, big, Q(1, 1 << bits))
    risk = SUPPLY*max(small, large)
    entropy = D+2*bits
    print("random t bits, small p, large p, union, bytes", bits,
          float(small), float(large), float(risk), (entropy+7)//8)
    return risk


def hybrid():
    # Higher digit pairs must be ordered. On the remaining low digit use
    # the gap bound in one complete block of p consecutive reduced indices.
    small = []
    for h in range(9, 36):
        digits = 37-h
        assert 3*(h+1)*digits <= 1083
        lower = max(1 << (3*h), BOUND)
        high_pass = Q(lower+1, 2*lower)**(digits-1)
        window = 1 << h
        low_pass = Q(1, window)+Q(2, lower)+Q((window-1)*(window-2), 6*lower)
        small.append(Q(9, 8)**2*high_pass*low_pass)
    p_inverse = Q(1, 1 << 108)
    large = p_inverse+gap(1 << 36, p_inverse, Q(1, 1 << 1086))
    risk = SUPPLY*max(large, max(small))
    print("hybrid, small p, large p, union", float(max(small)), float(large), float(risk))
    assert risk < Q(168, 10**6)


def probability():
    # Even-order Bonferroni sum for the event of one or more primes.
    lower = Q(0)
    for order in range(1, 21):
        placements = comb(SUPPLY, order)
        if order % 2:
            loss = Q(order**2, 2*(BOUND-order)) if order > 1 else 0
            lower += placements*RATE**order*(1-loss)
        else:
            lower -= placements*UPPER**order
    for half in (0, Q(1, 4), Q(1, 2), 1):
        mixture = sum(-expm1(SUPPLY*log1p(-float(RATE*(1+sign*half))))
                      for sign in (-1, 1))/2
        print("common relative half-width, chance", float(half), mixture)
    return lower


def cost(delta, risk):
    lower = probability()
    products = N_BITS-2+6*BOUND.bit_length()+4
    proof = products*SQUARE_SECONDS
    # One day for mask generation, drawing the words, extracting the first
    # pass and staging inputs, beyond the existing 75-day reserve.
    for ratio in (1, 2, 3):
        seconds = (YEAR-76)*86400-2*ratio*proof
        print("ratio, proof days, selection seconds, per call one/four",
              ratio, float(ratio*proof/86400), float(seconds),
              float(seconds/SUPPLY), float(seconds/(4*SUPPLY)))
    calls = 8_000_000
    spare = calls-SUPPLY-3
    expected_extra = SUPPLY*(delta+delta**2+delta**3)
    spill = expected_extra/spare
    assert calls*Q(5, 2) < (YEAR-76)*86400-2*proof
    one = lower-risk
    four = lower-SUPPLY*delta**4-spill
    print("early calls, mean extra cap, spill bound, four, one", calls,
          float(expected_extra), float(spill), float(four), float(one))
    assert four > Q(6, 10) and one > Q(68, 100)


if __name__ == "__main__":
    delta = fixed_top()
    risk = random_top(32768, 256, 128, 85)
    assert risk < Q(1, 2**60)
    assert random_top(3818, 106, 36, 36) < Q(2, 10000)
    hybrid()
    cost(delta, risk)
