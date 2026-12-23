"""Directed lift samples and a support bound for the actual 27-bit grid."""

import resource
from hashlib import sha256
from math import isqrt, prod

import numpy as np
from flint import arb, ctx, fmpz, nmod_mat

from grid_inspector_prune import CUTS, EXPECTED, generate, prime_list
from grid_inspector_signedsmall import masks, value
from grid_inspector_union import ARCHIVE, VARIABLE, P

END = 2_279_113
DIGEST = "f73a723fc6cec7f56c93299d473929bea33018acf02847d2e451dfc9b3d44768"


def direction(prime):
    """Return the primitive direction whose real part is 1 modulo eight."""
    for a in range(1, isqrt(prime) + 1, 2):
        b = isqrt(prime - a * a)
        if a * a + b * b == prime:
            c = a * a - b * b
            d = 2 * a * b
            assert c * c + d * d == prime * prime and c % 8 == prime % 8 == 1
            assert d % 4 == 0 and c != 0
            return c, d
    raise AssertionError("No split representation")


def fourth_power_join(p):
    """Independent split at bit 14 using one fourth power instead of four roots."""
    start = 8
    for s in ARCHIVE:
        start = start * (pow(2, s, p) - 1) % p
    low = [start]
    for r in VARIABLE[:14]:
        low += [x * (r % p) % p for x in low]
    buckets = {}
    for i, x in enumerate(low):
        buckets.setdefault(pow(x, 4, p), []).append(i)
    high = [p - 1]
    for r in VARIABLE[14:]:
        inv = pow(r, -4, p)
        high += [x * inv % p for x in high]
    return sorted((i << 14) + j for i, x in enumerate(high) for j in buckets.get(x, ()))


def read_directions(primes, before):
    after = before.copy()
    rows = []
    total = 0
    for p in primes:
        if p <= CUTS[-1] or p % 8 != 1:
            continue
        assert fmpz(p).is_prime()
        c, d = direction(p)
        raw = sorted(masks(p, 1))
        assert raw == fourth_power_join(p)
        kept = [a for a in raw if int(before[a >> 3]) >> (a & 7) & 1]
        word = 0
        for a in kept:
            # Direct witness at p, using the original archived powers.
            y = 8
            for s in ARCHIVE:
                y = y * (pow(2, s, p) - 1) % p
            for i, r in enumerate(VARIABLE):
                if a >> i & 1:
                    y = y * (r % p) % p
            y = y * y % p
            assert (y * y + 1) % p == 0 and value(a, p) == 0
            assert (
                sum(
                    (c - sign * d * y) % p == 0 and (sign * d + c * y) % p == 0
                    for sign in (-1, 1)
                )
                == 1
            )
            word ^= (1 << 27) | a
            after[a >> 3] &= 255 ^ (1 << (a & 7))
        total += len(kept)
        rows.append([word >> j & 1 for j in range(28)])
        if len(rows) in (1, 4, 29):
            print(
                "Direction, signed numerator, denominator component, hits, rank",
                p,
                c,
                d,
                len(kept),
                nmod_mat(rows, 2).rank(),
            )
    assert len(rows) == 29 and nmod_mat(rows, 2).rank() == 28
    assert int(np.bitwise_count(before ^ after).sum()) == total == 1864
    assert int(np.bitwise_count(after).sum()) == 35_852_234
    assert sha256(after).hexdigest() == DIGEST
    print("New eliminations, remaining, digest", total, 35_852_234, DIGEST)
    return after


def verified_mask():
    primes = prime_list(END)
    base = generate([p for p in primes if p <= CUTS[-1]])[-1]
    assert sha256(base).hexdigest() == EXPECTED[-1][1]
    return read_directions(primes, base)


def check_small_directions():
    # Exhaust x in the chosen residue class, independently of any rotation.
    modulus = 8191**2
    trials = hits = 0
    for p in prime_list(256):
        if p % 8 != 1:
            continue
        c, d = direction(p)
        residue = c * pow(p, -1, modulus) % modulus
        for scale in range(8, 129, 8):
            height = modulus * scale**2
            n = 1 + height**2
            direct = []
            for x in range(residue - height, height + 1, modulus):
                if x % 8 != 1:
                    continue
                y = isqrt(n - x * x)
                if y * y == n - x * x:
                    direct.append((x, y))
            rotated = []
            for sign in (-1, 1):
                x, rem = divmod(c - sign * d * height, p)
                if not rem:
                    rotated.append((x, abs(sign * d + c * height) // p))
            assert direct == rotated and len(direct) == int(n % p == 0)
            trials += 1
            hits += len(direct)
    assert (trials, hits) == (160, 10)
    print("Reduced direction checks and hits", trials, hits)


def bounds():
    r_bits = 2 * (3 + sum(ARCHIVE) - P + prod(VARIABLE).bit_length())
    assert r_bits == 1_038_594 and r_bits + END.bit_length() + 1 < 2 * (P - 1)
    # Only the first exponent at a prime below 2^28 can cost more
    # than one bit of divisor count per 28 bits of the label.
    top = arb(2) ** 28
    cutoff = CUTS[-1]
    assert 3**28 < cutoff * 2**28
    assert prod(p - 1 for p in (3, 5, 7, 11, 13)) == 5760
    extra = 5760 * ((top - cutoff) / 120120 + (top / cutoff).log())
    log_tau = arb(332_436_920) / 28 + extra / (28 * arb(2).log())
    assert log_tau < 12_531_765
    assert EXPECTED[-1][0] < 2**26
    exponent = 2 * P - 1 - (12_531_765 - 1 + 26)
    assert exponent == 152_648_075
    print("Log2 divisor bound", log_tau.str(14), "rank exceeds 2^", exponent)
    rate = prod(arb(p) / (p - 1) for p in prime_list(END)) / (
        332_436_920 * arb(2).log()
    )
    crossing = -arb(2).log() / (1 - rate).log()
    assert 6_125_359 < crossing < 6_125_360
    print("Modeled 50% crossing", crossing.str(15))


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (8, 9))
    ctx.threads = 1
    ctx.prec = 128
    bounds()
    check_small_directions()
    verified_mask()
