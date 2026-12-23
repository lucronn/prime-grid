"""Finite sieve and exposure checks for a contiguous window of the free lift."""

from collections import Counter
from fractions import Fraction as F
from math import ceil, isqrt

from structure import primes_through


K = 166_490_646
WIDTH = 55_000_000 - 47_693 - 16
SCALE = 1 << 96
GAMMA = F(6232 * 6931, 2 * 10**8)
INERT = F(1_197_660_572, 10**9)


def wheel_bounds():
    split = density = active = SCALE
    count = 0
    for p in primes_through(65536):
        if p < 5:
            continue
        if p % 8 in (1, 7):
            split = split * (p-1)**2 // p**2
            active = (active * (p-2) + p-1) // p
            density = density * (p-1)**2 // p**2
        elif p <= 1024:
            density = density * (p**2-1) // p**2
        else:
            continue
        count += 1
    assert count == 3352
    return F(split, SCALE), F(density, SCALE), F(active, SCALE)


def fixed_coordinate_loss(active):
    # P26 was rounded down in the earlier directed census.
    p26 = F(265801708855961769, 1 << 61)
    theta = F(2072, 1000)
    log_lower = F(6931, 10000)
    log_upper = F(694, 1000)
    available = 2**27 - 2 * theta * 2**14 - 16 * 2**16 * log_upper
    assert available > (K+2) * log_upper
    error = 12 * theta / (8192 * 26 * log_lower) + F(2, 2**26 - 2)
    p28 = p26 * F(26, 28) * (1-error)
    square = active / p28
    loss = F(1 + isqrt(int(square * SCALE**2)), SCALE)
    assert loss**2 > square
    return p28, loss


def prices():
    split, density, active = wheel_bounds()
    p28, loss = fixed_coordinate_loss(active)
    coefficient = INERT * loss / (GAMMA * split)
    print("Split, density, P16, P28 lower, loss, coefficient")
    print(*map(float, (split, density, active, p28, loss, coefficient)))
    false = (12 * 65536 * F(354, 10**8)
             / (F(849, 1024) * density * (2*K-450) * F(693147180, 10**9))
             + F(1, 2**80))
    assert false < F(7966, 10**11)
    print("Mark debit, all 386", float(false), float(386*false))

    def upper(bits):
        level = (bits-160)//2
        assert 20 < level and bits < 2**26
        return coefficient / (level-20) + F(1, 2**106)

    first = 202 + 2 * int(coefficient / (F(1, 100) - F(1, 2**106)))
    assert upper(first) < F(1, 100) <= upper(first-1)
    assert upper(10000) < F(1, 100)
    print("First under .01, preceding, new", first, float(upper(first-1)), float(upper(first)))
    for bits in (10000, 100000, 1000000, 10000000, WIDTH):
        probability = upper(bits)
        attempts = ceil(1 / (2*probability))
        print(bits, float(probability), attempts, (attempts-1).bit_length())


def roots():
    checked = wrong = 0
    for p in primes_through(97):
        if p < 5:
            continue
        for fixed in range(p):
            for moving_x in (True, False):
                predicted = 2 * int(p % 8 in (1, 7)) if fixed else 1
                actual = 0
                for t in range(p):
                    moving = 4 + 6*t
                    x, y = (moving, fixed) if moving_x else (fixed, moving)
                    actual += (2*y*y-x*x) % p == 0
                assert actual == predicted
                wrong += p % 8 in (1, 7) and actual != 2
                checked += 1
    assert wrong
    print("Local root checks, two-root failures", checked, wrong)


def windows():
    checked = different = singleton = 0
    for wheel in (5, 7, 35):
        for bits in range(1, 10):
            for offset in range(10-bits):
                mask = ((1 << bits)-1) << offset
                raw = [wheel-1 + wheel*z for z in range(512)]
                for disclose in (False, True):
                    modulus = 3 if disclose else 1
                    free_counts = Counter((z & ~mask, z % modulus) for z in range(512))
                    odd = modulus * wheel
                    raw_counts = Counter((v & ~mask, v % odd) for v in raw)
                    for z, v in enumerate(raw):
                        free = free_counts[z & ~mask, z % modulus]
                        physical = raw_counts[v & ~mask, v % odd]
                        for value, step, size in ((z, modulus, free), (v, odd, physical)):
                            residue = ((value & mask) >> offset) % step
                            assert size == 1 + ((1 << bits)-1-residue)//step
                            checked += 1
                        if bits == 1 and disclose:
                            assert free == 1
                            singleton += 1
                        different += free != physical
    assert different
    print("Fiber checks, one-bit pins, raw/free discrepancies", checked, singleton, different)


if __name__ == "__main__":
    prices()
    roots()
    windows()
