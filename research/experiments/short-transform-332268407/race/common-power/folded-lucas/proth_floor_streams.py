"""Verify two floor sums, the parity period, and a saved-mask width bound."""
from hashlib import sha256
from math import gcd, isqrt, lcm
from pathlib import Path

MASK_DIGEST = "32c47224b2df5a62e4268e96b1a120d2366dbb0699b86e43a5fec20f82a46984"
CASES = (
    (4, (1, 7), 1),
    (4, (1, 13), 209),
    (6, (1, 31), 25805),
    (6, (1, 7, 31), 25805),
    (6, (1, 7, 13), 54145),
    (6, (31, 61), 1550285),
    (6, (7, 13, 55), 418999),
)


def prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n) + 1))


def replay(m, multipliers, expected_period):
    scale = 1 << m
    common = lcm(*multipliers)
    # These conditions give n = 5 mod 12 and Jacobi(3,n) = -1.
    assert m >= 2 and m % 2 == 0
    assert all(0 < h < scale and h % 6 == 1 for h in multipliers)
    numbers = [1 + scale*h for h in multipliers]
    power = 3**(scale*common//2) + 1
    composites = [n for n in numbers if not prime(n)]
    hits = len(numbers) - len(composites)
    assert all(gcd(power, n) == (1 if n in composites else n) for n in numbers)

    upper = sum(power//n for n in numbers)
    lower = sum((power - 1)//n for n in numbers)
    assert upper - lower == hits
    modulus = 1 << 28
    assert (upper % modulus - lower % modulus) % modulus == hits

    period = lcm(*composites)
    assert period == expected_period
    # Dropping multiples of 2n from the numerator preserves quotient parity.
    residues = [(power % (2*n), n) for n in numbers]
    bits = bytes(sum(t*r//n for r, n in residues) % 2 for t in range(period))
    assert bits[1 % period] == upper % 2
    for t in range(period):
        reflected = sum(t % n != 0 for n in composites) % 2
        assert bits[t] ^ bits[-t] == reflected
    # A smaller positive cyclic shift would give an earlier full-word match.
    assert (bits + bits).find(bits, 1) == period
    print(m, multipliers, "primes", hits, "least period", period)


def width_bound():
    mask = Path(__file__).with_name("proth_divisor_band.bits").read_bytes()
    assert len(mask)*8 == 1 << 26 and sha256(mask).hexdigest() == MASK_DIGEST
    excluded = (1 << 26) - int.from_bytes(mask, "little").bit_count()
    assert excluded == 55_516_329
    m = 332_192_816
    lower_bits = m*excluded - 649*3**26
    assert lower_bits//8 == 2_099_056_842_738_367
    assert 8*excluded > m + 3226
    print("known composites", excluded, "period exceeds", lower_bits//8, "dense bytes")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to verify the controls")
    for case in CASES:
        replay(*case)
    width_bound()
