"""Checks for adaptive observations of a randomized pooled squaring chain."""

from collections import defaultdict
from fractions import Fraction
from math import gcd, isqrt, prod
from random import Random
from time import process_time

from flint import ctx, fmpz

M = 332_192_807
POPULATION = 11_187_444
WINDOWS = 100_000
ONE_STEP_BITS = 232_274 * 8 * 10**9
HISTORY_BITS = 9 * 8 * 10**12

# The eight reduced semiprimes from proth_cm58wrapgate.py at M=395.
SMALL_FACTORS = {
    41_165_473: 402_869_251, 10_036_025: 402_879_647,
    35_589_779: 402_910_771, 61_720_044: 402_928_387,
    29_319_318: 402_967_919, 25_196_236: 403_099_799,
    64_135_965: 403_145_759, 62_672_692: 403_315_567,
}


def estimates():
    # The character estimates are weakest at the smallest allowed prime.
    p = 1 << 28
    assert 4096**50 * p**26 < (p-1)**50
    assert 4095**2 * p < (p-1)**2
    lower = (POPULATION-12)*(M+28)
    upper = POPULATION*(M+63)
    assert 1+upper < 2**52
    root = isqrt(upper//29)+1
    log_sigma = 33_000_000
    # ln(2) > 0.69 and 1/sqrt(p) <= 2^-14.
    assert 200 * root * 2**14 < 69 * log_sigma * (2**14-1)
    # Reserve another bit and one more observation to recover parity of the input.
    cost = 1+52*(WINDOWS+2)+log_sigma
    one = lower//2-ONE_STEP_BITS-cost
    history = lower//50-HISTORY_BITS-cost
    assert one > 338_000_001 and history > 2_327_000_000_001
    print("Bounds on log2 B", lower, upper)
    print("Negative exponents before adding 1/B", one, history)


def query(x, middle, previous, h):
    """A parity query, an adaptively scaled leading bit and a changing modulus."""
    parity = x % 2
    high = int(2*(((3+2*parity)*middle+7) % h) >= h)
    modulus = 3+2*(parity ^ high)
    return parity, high, modulus, previous % modulus


def record(histogram, key, value):
    row = histogram[key]
    if not row:
        row.extend([0]*key[2])
    row[value % key[2]] += 1


def report(name, histogram):
    total = sum(sum(row) for row in histogram.values())
    success = sum(max(row) for row in histogram.values())
    reference = sum(Fraction(sum(row), len(row)) for row in histogram.values())
    print(name, "leaves, total, best, reference, advantage", len(histogram),
          total, success, float(reference), float((success-reference)/total))


def exhaustive():
    """At m=13 the full hidden coordinate can be enumerated exactly."""
    m = 13
    prime = 1+(29*13**2 << m)
    b = 1+(29 << m)
    assert fmpz(prime).is_prime() and b == 353*673
    h = b*prime
    a = pow(3, 29*13**2, prime)
    one, history = defaultdict(list), defaultdict(list)
    units = 0
    for y in range(b):
        x = a+prime*y
        q, r = divmod(x*x, h)
        key = query(x, x, x, h)
        modulus = key[2]
        assert q % modulus == (key[3]**2-r)*pow(h, -1, modulus) % modulus
        assert r == a*a % prime + prime*((prime*y*y+2*a*y+a*a//prime) % b)
        record(one, key, q)
        unit = gcd(b, x) == 1
        # Reach X_5 or X_8 without using the later answer to choose the time.
        step = 5+3*(x % 2)
        middle = pow(r, 1 << (step-1), h)
        previous = pow(middle, 1 << (11-step), h)
        last_q, last = divmod(previous*previous, h)
        assert gcd(last+1, h) == prime
        if unit:
            units += 1
            key = query(x, middle, previous, h)
            modulus = key[2]
            assert last_q % modulus == (key[3]**2-last)*pow(h, -1, modulus) % modulus
            record(history, key, last_q)
    assert units == 352*672
    report("Step 1", one)
    report("Step 12, small factors", history)


def rough_product():
    """Verify both the large-prime hypotheses and the randomized GCD on actual labels."""
    m = 395
    k = 29*(3073+6*54)**2
    prime = 1+(k << m)
    assert fmpz(prime).is_prime()
    factors = []
    for i, p in SMALL_FACTORS.items():
        n = 1+(29*(3073+6*i)**2 << m)
        assert n % p == 0
        factors.extend((p, n//p))
    assert len(set(factors)) == len(factors) == 16
    assert all(p > 2**28 and fmpz(p).is_prime() for p in factors)
    b = prod(factors)
    h = b*prime
    assert gcd(b, prime) == gcd(h, 15) == 1
    assert b.bit_length() < 4095 and (2**14+1)**16 < 2*(2**14)**16
    # Three observations, at most 16 leaves, sigma < 2.
    margin = (b.bit_length()-1)//50-4-4*12-1
    assert margin > 17
    a = pow(3, k, prime)
    rng = Random(20261220)
    for _ in range(64):
        x = a+prime*rng.randrange(b)
        assert gcd(x, b) == 1
        middle = pow(x, 1 << (5+3*(x % 2)), h)
        previous = pow(x, 1 << 11, h)
        key = query(x, middle, previous, h)
        modulus = key[2]
        q, last = divmod(previous*previous, h)
        assert q % modulus == (key[3]**2-last)*pow(h, -1, modulus) % modulus
        result = pow(fmpz(last), 1 << (m-1-12), fmpz(h))
        assert (result+1).gcd(h) == prime
    print("Rough B bits, negative exponent before 1/B, full chains",
          b.bit_length(), margin, 64)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    estimates()
    exhaustive()
    rough_product()
    print("CPU", process_time()-start)
