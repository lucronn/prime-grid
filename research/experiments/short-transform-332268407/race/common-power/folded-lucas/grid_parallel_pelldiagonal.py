"""Replay a fixed-point family of the d=8 exchange using only short residues."""

from hashlib import sha256
from math import gcd, isqrt, prod
from time import process_time

import gmpy2
import numpy as np
from flint import arb, ctx, fmpz, fmpz_poly

from grid_circle_certified import discriminant_allows_prime
from grid_strip_holdout import small_primes

FIRST = 11_922_305
LAST = 11_922_315
LIMIT = 1 << 30
# Descending coefficients of 4n(t), including the three vanishing low terms.
COEFFS = (9, 216, 1902, 6744, 5009, -12288, 3068, 1360, -516, 0, 0, 0, 4)


def exchange():
    """Check the full row, the fixed-u slices, and the effect of cutting at z=Y."""
    bound = 800
    ceiling = 2 * bound**2
    table = bytearray(ceiling + 1)
    for y in range(1, isqrt(ceiling // 8) + 1, 2):
        for x in range(1, isqrt(ceiling - 8 * y * y) + 1, 2):
            table[x * x + 8 * y * y] ^= 1
    slices = changed = 0
    for Y in range(1, bound, 2):
        all_z = below = 0
        for z in range(3, isqrt(2 * Y * Y) + 1, 2):
            if z * z % 16 == 9:
                mark = table[2 * Y * Y - z * z]
                all_z ^= mark
                if z < Y:
                    below ^= mark
        assert all_z == table[Y * Y]
        changed += below != all_z
        # Independently enumerate w,y at fixed u and recover each (z,x).
        projected = 0
        for u in range(1, Y, 2):
            radius = (Y * Y - u * u) // 4
            points = 0
            for w in range(1, isqrt(radius) + 1, 2):
                y = isqrt(radius - w * w)
                if y % 2 and y * y + w * w == radius:
                    z, x = u + 2 * w, abs(u - 2 * w)
                    if z * z % 16 != 9:
                        z, x = x, z
                    assert z * z % 16 == 9 and z * z + x * x + 8 * y * y == 2 * Y * Y
                    points += 1
            root = isqrt(radius // 2)
            assert points % 2 == (root % 2 == 1 and 2 * root * root == radius)
            projected ^= points % 2
            slices += points > 0
        assert projected == all_z
    print("Odd rows, nonempty u slices, changed parities at z<Y", bound // 2, slices, changed)

    # A single fixed point at this u can have a second representation at another u.
    for b in (3, 243):
        Y, u = 2 * b * b + 1, 2 * b * b - 1
        z = u - 2 * b
        n = 2 * Y * Y - z * z
        assert Y * Y == u * u + 8 * b * b
        solutions = []
        for y in range(1, isqrt(n // 8) + 1, 2):
            x = isqrt(n - 8 * y * y)
            if x * x + 8 * y * y == n:
                solutions.append((x, y))
        if b == 3:
            assert n == 601 and fmpz(n).is_prime() and solutions == [(23, 3)]
        else:
            assert n == 673 * 20_895_097
            assert solutions == [(118583, 243), (109513, 16083)]


def diagonal(t):
    a = t**3 + 4 * t * t - t - 1
    b = (t**3 + 7 * t * t - 2 * t) // 2
    Y = a * a + 2 * b * b
    u = a * a - 2 * b * b
    z, x, y = u + 2 * a * b, 2 * a * b - u, a * b
    n = 2 * Y * Y - z * z
    assert 0 < z < Y and 0 < x and u > 0
    assert Y % 8 == 3 and z % 8 == 5 and x % 2 == y % 2 == 1
    assert n == x * x + 8 * y * y == (a * (a - 2 * b)) ** 2 + (2 * b * (a + b)) ** 2
    assert (gcd(x, y) == 1) == (gcd(a, b) == 1)
    assert (gcd(Y, z) == 1) == (gcd(a, b) == 1 and (a + b) % 3 != 0)
    return n


def polynomial():
    t = fmpz_poly([0, 1])
    a = t**3 + 4 * t * t - t - 1
    twice_b = t**3 + 7 * t * t - 2 * t
    twice_Y = 2 * a * a + twice_b**2
    twice_z = 2 * a * a + 2 * a * twice_b - twice_b**2
    four_n = 2 * twice_Y**2 - twice_z**2
    assert four_n == fmpz_poly(list(reversed(COEFFS)))
    assert abs(int(a.resultant(twice_b))) == 159
    assert four_n.factor()[1] == [(four_n, 1)]


def reduced_proofs():
    """Use the known factor t^4 of n-1, with the extra factor two from oddness."""
    certified = []
    for t in range(21, 5102, 8):
        n = diagonal(t)
        F = 2 * t**4
        k, remainder = divmod(n - 1, F)
        assert remainder == 0 and n < F**3
        allowed = discriminant_allows_prime(k, F)
        if t >= 4096:
            h, s = divmod(k, F)
            assert 2 * s - 1 < 4 * h < 4 * s - 4 and allowed
        primes = [int(p) for p, _ in fmpz(t).factor()]
        accepted = (
            any(
                pow(base, n - 1, n) == 1
                and all(gcd(pow(base, (n - 1) // p, n) - 1, n) == 1 for p in primes)
                for base in (2, 3)
            )
            and allowed
        )
        assert accepted == bool(fmpz(n).is_prime())
        if accepted:
            certified.append(t)
    assert len(certified) == 20 and diagonal(101) == 3_192_199_191_960_113_444_426_377
    print("Certified t among 636 small labels", certified)


def direct_residue(k, modulus):
    """Evaluate 2Y²−z² with an independent power, on odd scalar moduli."""
    t = pow(fmpz(5), k, modulus)
    a = (t * (t * (t + 4) - 1) - 1) % modulus
    b = (t * (t * (t + 7) - 2) % modulus) * ((modulus + 1) // 2) % modulus
    Y = (a * a + 2 * b * b) % modulus
    z = ((a + b) ** 2 - 3 * b * b) % modulus
    return (2 * Y * Y - z * z) % modulus


def split_blocks():
    """Enumerate exactly the primes 8i+1 > 2^16, one interval of i at a time."""
    strikes = [(p, -pow(8, -1, p) % p) for p in small_primes(isqrt(LIMIT)) if p != 2]
    block = 1 << 21
    for start in range(1 << 13, LIMIT // 8, block):
        width = min(block, LIMIT // 8 - start)
        live = np.ones(width, dtype=bool)
        for p, strike in strikes:
            live[(strike - start) % p :: p] = False
        yield 8 * (np.flatnonzero(live).astype(np.int64) + start) + 1


def hits(k, primes):
    """Evaluate 4n two ways with signed 64-bit arithmetic at p < 2^30."""
    t = np.ones_like(primes)
    for bit in bin(k)[2:]:
        t = t * t % primes
        if bit == "1":
            t = 5 * t % primes
    value = COEFFS[0]
    for c in COEFFS[1:]:
        value = (value * t + c) % primes
    # Cross-check the entire block using the original coordinates modulo p.
    a = ((t * (t + 4) % primes - 1) * t - 1) % primes
    b = ((t * (t + 7) % primes - 2) * t % primes) * ((primes + 1) // 2) % primes
    Y = (a * a + 2 * b * b) % primes
    z = ((a + b) ** 2 - 3 * b * b) % primes
    assert np.array_equal(value, 4 * ((2 * Y * Y - z * z) % primes) % primes)
    # Evaluate an independent power at one modulus per block.
    mid = len(primes) // 2
    p = int(primes[mid])
    assert value[mid] == int(4 * direct_residue(k, p) % p)
    return primes[value == 0]


def sizes(k):
    # For these t, the terms below degree twelve contribute < 2^-100 in n/t^12.
    assert k >= FIRST - 2 and sum(map(abs, COEFFS[1:])) < 2**17
    log_n = 12 * k * arb(5).log() + (arb(9) / 4 + arb("0 +/- 1e-30")).log()
    return tuple(int((log_n / arb(base).log()).floor().unique_fmpz()) + 1 for base in (10, 2))


def screen():
    candidates = list(range(FIRST, LAST + 1, 2))
    assert sizes(FIRST - 2)[0] <= 100_000_000 < sizes(FIRST)[0]
    small = np.array(list(small_primes(1 << 16))[1:], dtype=np.int64)
    wheel = fmpz.primorial_ui(1 << 16) // 2
    failed = {}
    for k in candidates:
        divisors = hits(k, small)
        actual = direct_residue(k, wheel).gcd(wheel)
        assert actual == prod(map(int, divisors))
        if divisors.size:
            failed[k] = int(divisors[0])
    count = int(np.count_nonzero(small % 8 == 1))
    for primes in split_blocks():
        count += len(primes)
        for k in candidates:
            if k in failed:
                continue
            divisors = hits(k, primes)
            if divisors.size:
                failed[k] = int(divisors[0])
    assert count == 13_598_631
    assert [failed.get(k) for k in candidates] == [17, 382_347_481, 53, 17, 17, None]
    assert sizes(LAST) == (100_000_088, 332_193_100)
    for k in candidates:
        p = failed.get(k)
        if p:
            assert fmpz(p).is_prime() and direct_residue(k, p * p) % p == 0
        print("k, decimal digits, bits, first factor", k, *sizes(k), p)
    p = failed[FIRST + 2]
    assert direct_residue(FIRST + 2, p * p) == 361_713_354 * p
    print("Primes 1 mod 8 through", LIMIT, count)


def yield_check():
    """Compare the fixed points and two nearby values with the same order factor."""
    wheel = fmpz.primorial_ui(4096)
    counts = {shift: [0, 0, 0] for shift in (-16, 0, 16)}
    for t in range(5125, 5125 + 40 * 16384, 40):
        n = diagonal(t)
        power = t**4
        for shift, row in counts.items():
            candidate = n + shift * power
            assert candidate % 16 == 9 and candidate % (2 * power) == 1
            if fmpz(candidate).gcd(wheel) != 1:
                continue
            row[0] += 1
            if not fmpz(candidate).is_prime():
                continue
            row[1] += 1
            assert candidate < (2 * power) ** 3
            assert discriminant_allows_prime((candidate - 1) // (2 * power), 2 * power)
            factors = [int(p) for p, _ in fmpz(t).factor()]
            for base in range(2, 100):
                if all(
                    gcd(pow(base, (candidate - 1) // p, candidate) - 1, candidate) == 1
                    for p in factors
                ):
                    assert pow(base, candidate - 1, candidate) == 1
                    row[2] += 1
                    break
    print("Shift, survivors, primes, order certificates", counts)
    assert counts == {-16: [3117, 306, 306], 0: [3095, 284, 284], 16: [3145, 281, 281]}


def full_candidate():
    """Construct the integer from the Gaussian representation and check the split test."""
    t = gmpy2.mpz(5) ** LAST
    square = t * t
    cube = square * t
    a = cube + 4 * square - t - 1
    b = (cube + 7 * square - 2 * t) // 2
    n = (a * (a - 2 * b)) ** 2 + (2 * b * (a + b)) ** 2
    assert n.bit_length() == sizes(LAST)[1]
    digest = sha256(n.to_bytes((n.bit_length() + 7) // 8, "big")).hexdigest()
    assert digest == "fa9e99ed0a52058c501aec37844f294619ce9d33aa079bf04b9f486e8ab30401"
    assert gmpy2.gcd(n, gmpy2.primorial(2**20)) == 1
    exponent = (n - 1) // 5
    assert (exponent.bit_length() - 1, exponent.bit_count() - 1) == (332193096, 166091909)
    factor = 2 * square**2
    k, remainder = divmod(n - 1, factor)
    h, s = divmod(k, factor)
    assert remainder == 0 and 2 * s - 1 < 4 * h < 4 * s - 4
    print("Full candidate, byte digest and binary squarings", digest, exponent.bit_length() - 1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    exchange()
    polynomial()
    reduced_proofs()
    yield_check()
    screen()
    full_candidate()
    print("CPU seconds", process_time() - start)
