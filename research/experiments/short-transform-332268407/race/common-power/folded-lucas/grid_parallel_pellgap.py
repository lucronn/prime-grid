"""A CRT gap that makes an approximate product cutoff exact on Proth labels."""

from hashlib import sha256
from math import gcd, isqrt, prod

import numpy as np
from flint import arb, ctx, fmpz

from grid_parallel_pellpositivesquare import code
from grid_strip_holdout import small_primes
from sieve import prime_stats

T = 1 << 26
R = 4 * T
M = 332_192_807
Q_BITS = 180_000_000
LABEL_PRIME = (1 << 31) - 1
SURVIVORS = 7_159_297


def primary_mask(bound=T):
    """Return little-endian bits for 0 <= t < T with d=R−2−3t equal to p or 2p, p>bound."""
    if not T <= bound < R:
        raise ValueError("The primary cutoff requires T <= bound < 4T")
    step = 1 << 20
    # All d exceed T and avoid three. Test their odd part for compositeness.
    roots = [(p, ((R - 2) * pow(3, -1, p)) % p) for p in small_primes(isqrt(R)) if p > 3]
    packed = bytearray()
    for base in range(0, T, step):
        d = R - 2 - 3 * np.arange(base, base + step, dtype=np.int32)
        keep = ((d % 2 == 1) & (d > bound)) | ((d % 4 == 2) & (d > 2 * bound))
        for p, root in roots:
            keep[(root - base) % p :: p] = False
        packed.extend(np.packbits(keep, bitorder="little"))
    return packed


def special_congruences(center, bound):
    """Assign the signed powers of two in the target and gap to separate auxiliary primes."""
    assert center % 3 in (0, 1)
    p = center + bound
    for exponent in range(center.bit_length()):
        d = 1 << exponent
        if (center - d) % 3 != 2:
            d = -d
        if -bound <= d <= center - 2:
            p += 1
            while p == LABEL_PRIME or not fmpz(p).is_prime():
                p += 1
            yield d, p


def prime_classes(center, bound):
    """Count primes by residue modulo three on the distinct floor quotients of 2R."""
    n = 2 * center
    root = isqrt(n)
    values = [n // i for i in range(1, root + 1)]
    values.extend(range(n // root - 1, 0, -1))
    one = {v: (v + 2) // 3 - 1 for v in values}
    two = {v: (v + 1) // 3 for v in values}
    for p in range(2, root + 1):
        if one[p] == one[p - 1] and two[p] == two[p - 1]:
            continue
        # Multiplication by a prime congruent to two swaps the nonzero classes.
        left, right = (one, two) if p % 3 == 1 else (two, one)
        u, v = left[p - 1], right[p - 1]
        for limit in values:
            if limit < p * p:
                break
            other = limit // p
            one[limit] -= left[other] - u
            two[limit] -= right[other] - v
    for end in (bound, center // 2, center):
        assert one[end] + two[end] + 1 == prime_stats(end)[0]
    from_prime, from_double = (one, two) if center % 3 == 0 else (two, one)
    return (
        one[bound] + two[bound] - 1,
        from_prime[center] - from_prime[bound],
        from_double[center // 2] - from_double[bound],
    )


def full_size():
    assert M % 31 == 0 and M % 2 == 1 and fmpz(LABEL_PRIME).is_prime()
    assert 2 * 3 * T < LABEL_PRIME
    log10_two = arb(2).log() / arb(10).log()
    assert (M + 1) * log10_two > 99_999_999
    assert (M + 28) * log10_two < 100_000_008
    for center, bound, q, expected in (
        (R, T, Q_BITS, (3_957_807, 5_336_384, 1_822_913)),
        (9 * T // 2, 3 * T // 2, 170_000_000, (5_797_404, 5_278_527, 1_349_842)),
    ):
        assert center - bound == 3 * T and center <= 4 * bound < bound**2
        special = list(special_congruences(center, bound))
        assert len(special) == 28 and special[-1][1] < 1 << 29
        assert all((center - d) % 3 == 2 and p > center + bound for d, p in special)
        counts = prime_classes(center, bound)
        assert counts == expected
        bits = counts[0] * (bound - 1).bit_length() + 33 + len(special) * 29
        assert q + bits < M and 2 * q > M + 28
        print(
            "Center, bound, last exception, CRT bit bound, prime, twice prime",
            center,
            bound,
            special[-1],
            bits,
            *counts[1:],
        )
    packed = primary_mask()
    assert int.from_bytes(packed, "little").bit_count() == SURVIVORS
    digest = sha256(packed).hexdigest()
    assert digest == "077fa5ff926f72549ee25b278f5919ebb0295a2a94cba00f625cb6902de3c852"
    print("Primary mask SHA-256", digest)


def small_crt(b, secondary):
    """Build a reduced CRT shift, check the complete gap and certify every small candidate."""
    t_count = 1 << b
    bound = 3 * t_count // 2 if secondary else t_count
    center = 3 * t_count + bound
    special = list(special_congruences(center, bound))
    conditions = [(center, p) for p in small_primes(bound) if p > 3]
    conditions.extend((center - d, p) for d, p in special)
    wheel = prod(p for _, p in conditions)
    period = 3 * LABEL_PRIME * wheel
    m = 31
    while m <= 2 * period.bit_length() + b + 6:
        m += 62
    q = (m + b + 3) // 2
    power = 1 << m
    z, product = 0, 3 * LABEL_PRIME
    for h, p in conditions:
        residue = -(1 + h * power) * pow(2, -q, p) % p
        z += product * ((residue - z) * pow(product, -1, p) % p)
        product *= p
    k = 1 + (z << q)
    assert product == period and k < power and (1 << (2 * q)) > 4 * t_count * power
    assert all((k + h * power) % p == 0 for h, p in conditions)
    survivors = primes = gap = 0
    for h in range(2, center + bound + 1, 3):
        n = k + h * power
        assert n % 24 == 17 and n % LABEL_PRIME == h + 1
        allowed = gcd(n, wheel) == 1
        d = center - h
        odd_part = d // 2 if d % 2 == 0 else d
        assert allowed == (odd_part > bound and fmpz(odd_part).is_prime())
        if h >= 3 * t_count:
            assert not allowed
            gap += 1
            continue
        survivors += allowed
        prime = bool(fmpz(n).is_prime())
        assert prime == (pow(3, (n - 1) // 2, n) == n - 1)
        assert not prime or allowed
        primes += prime
    print(
        "Small CRT, secondary, b, m, survivors, primes, excluded gap",
        secondary,
        b,
        m,
        survivors,
        primes,
        gap,
    )
    return survivors, primes, gap


def check_gates():
    """Exhaust all contributing pairs on small candidate grids having an empty boundary."""
    wheel = prod(small_primes(127))
    grids = pairs = accepted = targets = primes = 0
    b = 2
    count = 1 << b
    for m in range(11, 20, 2):
        power = 1 << m
        q = (m + b + 3) // 2
        for z in range(0, 1 << (m - q), 3):
            k = 1 + (z << q)
            if any(gcd(k + h * power, wheel) == 1 for h in range(3 * count + 2, 6 * count, 3)):
                continue
            grids += 1
            # Every pair admitted by either gate lies below 6TQ. Double this cap to test rejections.
            cap = 12 * count * power
            parity = [0] * count
            for a in range(1, isqrt(cap) + 1, 2):
                if gcd(a, wheel) > 1:
                    continue
                first = k * pow(a, -1, power) % power
                for other in range(first, cap // a + 1, power):
                    if other < a or a * other % 3 != 2 or gcd(other, wheel) > 1:
                        continue
                    x, y = (a, other) if a % 3 == 1 else (other, a)
                    assert x % 3 == 1 and y % 3 == 2 and y >= 5
                    n = x * y
                    h, rem = divmod(n - k, power)
                    assert rem == 0 and h % 3 == 2
                    wanted = h < 3 * count
                    assert (code(x) + code(y) <= 2 * (m + b + 1)) == wanted
                    lengths = (x.bit_length() - 1) + ((y // 3).bit_length() - 1)
                    assert (lengths <= m + b - 1) == wanted
                    pairs += 1
                    if wanted:
                        accepted += 1
                        parity[h // 3] ^= int(fmpz(x).moebius_mu() != 0)
            for t, value in enumerate(parity):
                n = k + (2 + 3 * t) * power
                assert value == fmpz(n).is_prime()
                targets += 1
                primes += value
    assert (grids, pairs, accepted, targets, primes) == (10, 66, 24, 40, 12)
    print(
        "Reduced grids, pairs, accepted, targets, primes", grids, pairs, accepted, targets, primes
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the replay")
    ctx.threads = 1
    ctx.prec = 128
    full_size()
    controls = [small_crt(b, secondary) for b in (2, 4, 6) for secondary in (False, True)]
    assert tuple(map(sum, zip(*controls))) == (68, 2, 141)
    check_gates()
