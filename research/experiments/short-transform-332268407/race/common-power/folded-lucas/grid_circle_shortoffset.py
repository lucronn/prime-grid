"""Keep a common Proth sieve across all random offsets and bound parity errors."""
from hashlib import sha256
from math import isqrt, prod

import numpy as np
from flint import arb, ctx, fmpz

from grid_circle_offset import is_square
from grid_straight_transfer import ELIGIBLE, remaining_mask
from proth_eta import COUNT, EXPONENT, SURVIVORS, mask_check
from sieve import prime_stats

Y = 1 << 25
M = 170_000_001  # exponent of two in the common translation
BITS = 112_000_000
WIDTH = EXPONENT+28
COMMON = 6_524_294
DIGEST = "5a5bdf766692e0a3f0807f50ec4710854e20d5b1659ea634d53f6930af152942"


def prime_table():
    flags = np.ones(Y//2, dtype=bool)
    for p in range(3, isqrt(Y)+1, 2):
        if flags[p//2]:
            flags[p*p//2::p] = False
    primes = np.flatnonzero(flags)[2:]*2+1  # omit the initial entries 1 and 3
    assert (len(primes)+2, int(primes.sum())+5) == prime_stats(Y)
    return primes


def firsts(primes):
    """Vectorized inverse power and an independent positive-power check."""
    value = np.ones_like(primes)
    for bit in bin(EXPONENT)[2:]:
        value = value*value % primes
        if bit == "1":
            value = (value+(value & 1)*primes)//2
    scaled = -2-value
    scaled += (-scaled*(primes % 3) % 3)*primes
    roots = (scaled//3) % primes
    residue = (2+3*roots) % primes
    power = np.full_like(primes, 2)
    for bit in reversed(bin(EXPONENT)[2:]):
        if bit == "1":
            residue = residue*power % primes
        power = power*power % primes
    assert np.all(residue == primes-1)
    return roots


def common_mask(primes=None):
    """Low bit first, exactly the same sieve for every offset in this family."""
    if primes is None:
        primes = prime_table()
    flags = np.ones(COUNT, dtype=bool)
    for start in range(0, len(primes), 1 << 16):
        block = primes[start:start+(1 << 16)]
        roots = firsts(block)
        split = np.searchsorted(block, 1 << 16)
        for p, r in zip(block[:split], roots[:split]):
            flags[r::p] = False
        block, roots = block[split:], roots[split:]
        while len(block):
            take = roots < COUNT
            if not np.all(take):
                block, roots = block[take], roots[take]
            flags[roots] = False
            roots += block
    raw = np.packbits(flags, bitorder="little").tobytes()
    assert sha256(raw).hexdigest() == DIGEST
    return raw


def wheel_bounds(primes):
    """Bound the primorial bit count and P=product p/(p-1) rigorously."""
    max_bits = sum(len(primes)-int(np.searchsorted(primes, 1 << b, side="right"))
                   for b in range(25))
    assert max_bits == 49_323_713
    assert M+BITS+2+max_bits < EXPONENT
    assert M*2 > WIDTH and M % 2 == 1
    assert (EXPONENT+4)*arb(2).log() > 100_000_000*arb(10).log()
    assert WIDTH*arb(2).log() < 100_000_008*arb(10).log()

    # Use the midpoint and trapezoid inequalities for 1/x on [p-1,p].
    scale = 1 << 40
    assert 2*scale*len(primes) < 1 << 63
    lower = int((2*scale//(2*primes-1)).sum())
    upper = int(((scale+primes-1)//primes+(scale+primes-2)//(primes-1)).sum())
    low = 3*(arb(lower)/scale).exp()
    high = 3*(arb(upper)/(2*scale)).exp()
    assert arb("30.82099") < low < high < arb("30.95078")
    print("Wheel bounds", low, high)
    return low, high


def error_bound():
    log2 = arb(2).log()
    split = (WIDTH+3)//3
    u = arb("1.51012")/(Y*arb(Y).log())
    short = 62*(u/(1-u)+arb(2)**(128-BITS))/((BITS-257)*log2)
    middle = arb(2)**-128 + arb(2)**(split-BITS)
    tail = arb(2)**(WIDTH+2-2*split-BITS)
    bound = COMMON*(short+middle+tail)
    assert split == 110_730_946 and bound < arb("1.354e-8") < arb(2)**-26
    print("Unconditional batch error upper bound", bound)


def model(low, high):
    """Conditional on independent prime events at the local sieve density."""
    least = low/(WIDTH*arb(2).log())
    most = high/(EXPONENT*arb(2).log())
    for size in (COMMON, SURVIVORS, ELIGIBLE):
        print("Modeled discovery probability", size,
              1-(1-least)**size, 1-(1-most)**size)
    median = arb("0.5").log()/(1-least).log()
    assert 5_178_387 < median < 5_178_388


def scaled(e, m, size, bits, wheel):
    """Enumerate every shift. Compare the actual mask, Gaussian bit and Proth test."""
    modulus = (3*prod(wheel)) << m
    base = [1+((2+3*t) << e) for t in range(size)]
    reference = [all(n % q for q in wheel) for n in base]
    prime_count = passes = extras = survivors = 0
    for h in range(1 << bits):
        for n0, expected in zip(base, reference):
            n = n0+modulus*h
            assert n % 24 == 17 and n < 1 << (2*m)
            live = all(n % q for q in wheel)
            assert live == expected
            prime = pow(3, n//2, n) == n-1
            assert prime == bool(fmpz(n).is_prime())
            count = sum(is_square(n-y*y) for y in range(4, isqrt(n)+1, 4))
            odd = count % 2
            assert not prime or (live and odd)
            prime_count += prime
            passes += odd
            extras += live and odd and not prime
            survivors += live
    print("e, m, positions, retained, primes, parity hits before sieve, extra after sieve",
          e, m, size << bits, survivors, prime_count, passes, extras)
    return extras


def main():
    ctx.prec = 128
    ctx.threads = 1
    primes = prime_table()
    low, high = wheel_bounds(primes)
    mask = int.from_bytes(common_mask(primes), "little")
    assert mask.bit_count() == COMMON and mask & -mask == 1 << 9
    old = mask_check()
    latest = int.from_bytes(remaining_mask(), "little")
    assert old & ~mask == 0 and latest & ~old == 0
    print("Nested mask populations", mask.bit_count(), old.bit_count(), latest.bit_count())
    error_bound()
    model(low, high)
    extras = scaled(13, 9, 4, 3, [5])
    extras += scaled(17, 13, 32, 5, [5, 7])
    extras += scaled(21, 15, 16, 4, [5, 7, 11])
    assert extras > 0


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
