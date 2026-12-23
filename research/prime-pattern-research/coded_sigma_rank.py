"""Full-root crossing bounds for coded_sigma.md, with toy physical CRT grids."""

from fractions import Fraction as F
from math import gcd, prod

from coded_sigma import safe_primes
from cubic_orientation import crt
from probe import HI, LO
from summatory_price import DRAW, HALF, OPTIMUM, PRIMORIAL_BITS
from word_sigma import HIGH_BITS, LOW_BITS, S
from word_sigma_rank import auxiliaries


CUT = 1_141_000
MASKS = 161
FREE = 167_900_000


def price(q, modulus, primes):
    assert len(primes) == len(set(primes)) == 1024
    assert all(2**71 < p < 2**87 and (p+1) % q == 0 for p in primes)
    bits = modulus.bit_length()
    assert bits == 96*71
    mask_bound = MASKS*(bits+3*90)
    assert mask_bound < CUT
    starts = LOW_BITS-S-PRIMORIAL_BITS-bits-1
    assert starts-CUT-mask_bound-2 > FREE > HALF+128
    ratio = 1/(F(31, 1000)*(1-F(48, 2**70))*(1-F(MASKS, 2**71)))
    assert ratio < F(3227, 100)
    print("cut, mask bits ceiling, free bits, slope ratio cap", CUT, mask_bound, FREE, float(ratio))
    for h in (OPTIMUM, 9_000_000):
        eligible = h-2**23+1
        multiple = 2
        if h < OPTIMUM:
            eligible += 1+95*(h-1)//len(primes)
            multiple = 1
        mean = eligible*2*ratio/(FREE*LO)
        nuisance = 2*h*((1+HALF*HI)/(q-1)+DRAW)
        assert nuisance < F(3, 10**6)
        assert mean/multiple+nuisance < 1
        assert h*HIGH_BITS+1 < (q-1)//2
        print("h, eligible, mean cap, nuisance, bad diagonal",
              h, eligible, float(mean), float(nuisance), float(mean/multiple+nuisance))


def valuation(n, p):
    assert n
    e = 0
    while n % p == 0:
        n //= p
        e += 1
    return e


def condition(prime, shifts):
    other = [valuation(d, prime) for d in shifts[1:]]
    exponent = max(other)+1
    if (exponent+sum(other)) % 2 == 0:
        exponent += 1
    banned = {sign*d % prime for d in shifts for sign in (1, -1)}
    z = next(i for i in range(1, len(banned)+2) if i not in banned)
    return prime**(exponent+1), prime**exponent, z


def grids(primes, q):
    tests = 0
    for width in (3, 5):
        selected = primes[:width+1]
        shifts = [0, 1, 2, *(p**(1+i % 2) for i, p in enumerate(selected))]
        constraints = [condition(p, shifts) for p in selected]
        cut = 1 << prod(c[0] for c in constraints).bit_length()
        slope = 2**12*105*q*q
        assert all(gcd(p, slope) == 1 for p in selected)
        for sentinel in (False, True):
            highs, lows = {}, {}
            for code in range(1 << width):
                if not sentinel and code.bit_count() % 2:
                    continue
                low = high = 0
                period = 1
                for i, (modulus, power, z) in enumerate(constraints):
                    bit = (code >> i) & 1
                    sign = (2*bit-1) if i < width or not sentinel else 0
                    low_target = bit*z*pow(slope, -1, modulus) % modulus
                    high_target = (power+sign*z-1-slope*low_target)*pow(slope*cut, -1, modulus)
                    low = crt(low, period, low_target, modulus)
                    high = crt(high, period, high_target, modulus)
                    period *= modulus
                assert 0 <= low < cut
                highs[code], lows[code] = high, low
            for row, high in highs.items():
                for col, low in lows.items():
                    start = 1+slope*(cut*high+low)
                    total = 0
                    for i, p in enumerate(selected):
                        exponent = sum(valuation(start+d, p) for d in shifts)
                        required = ((row ^ col) >> i & 1) or (sentinel and i == width)
                        assert exponent % 2 == required
                        if required:
                            sigma = (p**(exponent+1)-1)//(p-1)
                            assert valuation(sigma, q) == 1
                            total += 1
                        else:
                            assert exponent == 0
                    assert (total == int(sentinel)) if row == col else (total >= 2)
                    tests += 1
    print("physical crossed entries including auxiliary overlaps", tests)


if __name__ == "__main__":
    codes = safe_primes()
    q = codes[23]
    primes = auxiliaries(q, 1024, max_bits=87)
    price(q, prod(codes)**2, primes)
    grids(primes, q)
