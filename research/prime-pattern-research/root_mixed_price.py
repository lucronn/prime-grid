"""Conditional prices and representation sizes for the prespecified radix solver."""

from collections import Counter
from fractions import Fraction as Q
from math import ceil, comb
from random import Random

from bank_prefix import supply
from binary_rank import timed
from character import jacobi
from cubic_short import BITS, X, draw_bank
from cubic_sign_price import ROOM
from cycle_bit import SQUARE_SECONDS
from dyadic import N_BITS
from eta import SUPPLY
from probe import HI
from root_real_price import BIAS, REQUESTS
from signed_price import geometric


M = 1 << 20
SHORT = 1 << 159


def budget():
    length = 1024
    h = ceil(Q(61*SUPPLY, 100))
    cap = Q(2009, 1000)
    delta = 32*length*BIAS
    mean, second = geometric(Q(1, 2), REQUESTS)
    gap = h*(cap-mean-REQUESTS*delta)-REQUESTS
    variance = h*(second-mean**2+REQUESTS**2*delta)+3*h*h*REQUESTS**2*delta
    over = variance/(variance+gap**2)
    false = h*(Q(1, 2**REQUESTS)+delta)
    mu = length*(Q(1, 4)-BIAS)
    assert (mu-127)**2/(2*mu) > 46*HI
    shortage = Q(h, 2**46)
    raw = 32
    expected = 8*h*cap
    margin = raw*h-expected
    bernstein = margin**2/(2*length*(expected+margin/3))
    assert margin > 0 and bernstein > 128*HI
    # w(t) <= t. Sum over the entire short integer interval before rounding.
    small = Q(134*1000, 123)*Q(SHORT, X)**2*length
    small += Q(314, 100)*BITS*HI*comb(length, 2)/X
    small += Q(314, 100)*length*SUPPLY*(N_BITS+28)*HI/X
    setup = Q(length//REQUESTS, 2**65)+small
    chance = supply(h)-over-false-shortage-setup-Q(1, 2**128)
    seconds = (ROOM*SUPPLY-60-Q(raw*h, 10000))/(cap*h)
    assert chance > Q(1, 2)
    print("prefix, supply, over, false, shortage, raw exponent, setup", h,
          *map(float, (supply(h), over, false, shortage, bernstein, setup)))
    print("conditional chance, seconds, product slots", float(chance),
          float(seconds), int(seconds/SQUARE_SECONDS))
    return seconds


def sizes(seconds):
    bits = M*BITS
    # Distinct signed r run from 1-m through m-3 in steps of two.
    differences = M-1
    bandwidth = 320*10**9
    print("field bytes, literal field size bits, packed convolution bits",
          bits//8, bits, (2*BITS+20)*M)
    for groups in (1, 16, differences, M//2-1, 16*differences):
        writes = Q(bits*groups, 8*bandwidth)
        print("groups, one dense write seconds, per-group allowed ms",
              groups, float(writes), float(1000*seconds/groups))
    for b in (128, 158):
        guard = max(0, 2*b+20+3-N_BITS//M)
        print("digit bits, guard, square input bit cap", b, guard, N_BITS+guard*M+b+1)
    # For even j and odd i the fractional numerators permute each parity class.
    # 2x-y >= m leaves y in [0, 2x-m], y even for each x odd > m/2.
    count = (M//4)*(M//4+1)
    assert count == sum(x-M//2+1 for x in range(M//2+1, M, 2))
    print("odd-k dyadic exclusions, all pairs, fraction", count, M*M//4, count/(M*M//4))
    for size in (4, 8, 16, 32, 64):
        small = sum(2*(i*N_BITS % size)-(j*N_BITS % size) >= size
                    for i in range(1, size, 2) for j in range(0, size, 2))
        assert small == (size//4)*(size//4+1)


def diagnostic(seconds):
    counts, times = Counter(), Counter()
    with timed(times, "sample"):
        bank = draw_bank(32, Random(20261216), counts)
        assert len(set(bank)) == 32 and min(bank) > SHORT
    with timed(times, "prepare"):
        fixed = [(ell, pow(2, N_BITS, ell)) for ell in bank]
    costs = []
    with timed(times, "filter"):
        for k in range(1, 47, 3):
            for ell, step in fixed:
                counts["raw"] += 1
                c = step*k % ell
                if ell % 4 == 1 and jacobi(c, ell) == -1:
                    assert c != 1
                    counts["positive" if jacobi(1-c, ell) == 1 else "negative"] += 1
                    exponent = (ell-1)//2
                    costs.append(exponent.bit_length()-1+exponent.bit_count()-1+40+3)
    print("seeded filter", dict(counts), dict(times))
    average = Q(sum(costs), len(costs))
    print("products per successful field root min, mean, max", min(costs), float(average), max(costs))
    print("one and two roots at equal per-product cost, allowed ms for two",
          float(average*SQUARE_SECONDS), float(2*average*SQUARE_SECONDS), float(500*seconds/average))


if __name__ == "__main__":
    allowance = budget()
    sizes(allowance)
    diagnostic(allowance)
