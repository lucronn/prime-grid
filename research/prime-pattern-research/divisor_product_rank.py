"""Unconditional raw-root and projected-prefix obstructions for the power product."""

from fractions import Fraction
from math import prod

from divisor_product import power_product
from primitive import divisors
from probe import HI
from word_sigma import (BLOCK, HIGH_BITS, MIN_BLOCK_BITS, Q, R, SMALL, TAKE, constants)
from word_sigma_rank import CUT, SENTINEL, WIDTH, auxiliaries, mask_counts


def bounds():
    constants()
    band, half = mask_counts()
    step = prod(Fraction(p, p-1) for p in SMALL)
    low = Fraction(62, 1000)*step
    high = Fraction(1, 16)*step/(1-Fraction(band, BLOCK))
    pair = low**2*(1-Fraction(1, 41))
    short = BLOCK*low/(BLOCK*low-TAKE)**2
    fixed = 160*(WIDTH+2)+64
    assert 49_323_715+fixed < CUT
    free = MIN_BLOCK_BITS-CUT-fixed-26*SENTINEL-2
    assert free > half+128
    tv = Fraction(1, 2**128)
    harmonic = 1+HI*half
    assert R % 3 == 2 and (BLOCK+1)*2**35 < R
    r_primes = auxiliaries(R)
    assert all(p % Q not in (0, 1, Q-1) for p in r_primes)
    divisor = BLOCK*(Fraction(1, 2**35)+2*harmonic/(R-1)+2*tv)
    cube = BLOCK*(Fraction(1, 2*BLOCK**2)+tv)
    assert (HIGH_BITS+2)//3+128 < free
    assert pair-short-divisor-cube-tv > Fraction(42, 1000)
    print("raw root: divisor, cube, positive mass", *map(float, (divisor, cube,
          pair-short-divisor-cube-tv)))
    q_primes = auxiliaries(Q, WIDTH+2)
    assert all((p+1) % (Q*Q) for p in q_primes)
    prefix = SENTINEL*high/(SENTINEL*low-TAKE//512)**2
    assert SENTINEL*low > TAKE//512
    loss = SENTINEL*(2*harmonic/(Q-1)+2*(Fraction(2*BLOCK, Q-1)+harmonic/Q)+tv)
    assert pair-short-prefix-loss-tv > Fraction(43, 1000)
    print("projected prefix: free bits, prefix loss, divisor loss, positive mass",
          free, *map(float, (prefix, loss, pair-short-prefix-loss-tv)))


def small():
    # Compare the forced local mechanisms directly with full product-divisor enumeration.
    q = 23
    r = (q-1)//2
    counts = [0, 0]
    for n in range(1, 1024, 2):
        ds = divisors(n)
        for i, (order, a, b) in enumerate(((r, 43, 109), (q, 137, 229))):
            assert (a+1) % (2*order) == (b+1) % (2*order) == 0
            assert divisors(a) == [1, a] and divisors(b) == [1, b]
            if any(n % p == 0 for p in (a, b, q)) or sum(ds) % order == 0:
                continue
            first = power_product(divisors(n*a), q**3)
            second = power_product(divisors(n*a*b), q**3)
            if i == 0:
                assert first % q != 1 and second % q == 1
            else:
                assert pow(first, q-1, q*q) != 1 and pow(second, q-1, q*q) == 1
            counts[i] += 1
    print("direct diagonal and crossing pairs", counts)


if __name__ == "__main__":
    bounds()
    small()
