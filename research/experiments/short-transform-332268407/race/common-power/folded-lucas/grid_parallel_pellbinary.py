"""Binary diagonal grid. Screen from residues and test the order identity on controls."""

from hashlib import sha256
from math import ceil, expm1, isqrt, lcm, log, log1p, prod
from time import process_time

import gmpy2 as gmp
import numpy as np
from flint import arb, ctx, fmpz, fmpz_mpoly_ctx

from grid_parallel_pelldiagonal import COEFFS
from grid_parallel_pellorder import coefficients

M = 13_841_367
S = 110_730_958
SIZE = 1 << 26
CHUNK = 1 << 18
SPARSE_DIGEST = "ff99cbe613fbd4dfe3c4eb87f753fbd1d05836577f15f923cf019b4a486c479a"


def sparse_depth(s):
    return (4 * s - 32 + 4) // 5


def identities():
    """Retain the residual of the product equation in both branches."""
    r, h, u, j = fmpz_mpoly_ctx.get(("r", "h", "u", "j")).gens()
    t = r**2
    d, tail = coefficients(t)
    m = j + 12288 * h
    four_v = j * r**7 + h * r * tail - 4 * u
    residual = u * four_v - h * r**2 * d + m
    four_n = 4 + h * t**4 * (t**4 * d - 12288 * t**3 + tail)
    assert (1 + u * r**7) * (4 + four_v * r**7) - four_n == r**14 * residual
    ell = (j * t + 3068 * h) * u - h * r * (9 * t**2 + 216 * t + 1902)
    w = j * u
    diff = w - 9 * h * r**3
    z = diff - 216 * h * r
    k = j * z + 27612 * h**2 * r
    assert t * z == 1902 * h * r - 3068 * h * u + ell
    assert t * k == h * r * (1902 * j - 662688 * h) + j * ell - 3068 * h * z
    main = 1902 * h * j**2 - 674928 * h**2 * j + 84713616 * h**3 + 324 * h**2
    err = (
        6744 * h * j**2 * r**2 * t
        - 1360 * h * j * diff * r * t
        + 5009 * h * j**2 * r**2
        + 516 * h * j * w * r
        + 4 * diff * (w + 9 * h * r**3)
        - m * j**2
    )
    assert (j * t + 3068 * h) * k * r * t**2 == main * r**2 * t**2 + err + j**2 * residual
    integer = 767 * ell - 340 * z
    assert r**3 * t * integer == (
        4525968 * h * r**2 * t
        - 340 * ell * r * t
        + 767 * h * r * (5009 * r + 516 * u)
        + 767 * (4 * u**2 - m + residual)
    )


def controls():
    # These two rows meet the size hypothesis for every h in the sample.
    for m, winner in ((112, 3473), (113, 3311)):
        a = step(m)
        assert m >= 64 + 4 * (4095).bit_length()
        hits = []
        for h in range(5, 4096, 6):
            n = 1 + h * a
            prime = bool(fmpz(int(n)).is_prime())
            x = gmp.powmod(3, (n - 1) >> (7 * m), n)
            passed = gmp.powmod(x, 1 << (7 * m - 1), n) == n - 1
            assert prime == passed
            if passed:
                hits.append(h)
        assert hits == [winner]
        members = [5, 11, 17, 29, winner - 6, winner, winner + 6]
        product = prod(1 + h * a for h in members)
        y = gmp.powmod(3, a // 2, product)
        expected = 1 + winner * a
        for v in (1, 3, 5, winner - 2, winner, winner + 2, 3 * winner):
            assert gmp.gcd(product, gmp.powmod(y, v, product) + 1) == (
                expected if v % winner == 0 else 1
            )
        for p, _ in fmpz(winner).factor():
            assert gmp.powmod(-y, winner // int(p), expected) != 1
        print("Binary control m and primes", m, hits)


def geometric():
    # Small illustrative row outside the size theorem. Check every sample directly.
    a = step(6)
    members = [5, 11, 17, 29, 395, 413, 4025]
    numbers = {h: 1 + h * a for h in members}
    primes = [h for h, n in numbers.items() if fmpz(int(n)).is_prime()]
    periods = {}
    for h in primes:
        n = numbers[h]
        unit = -gmp.powmod(3, a // 2, n) % n
        periods[h] = next(i for i in range(1, h + 1) if h % i == 0 and gmp.powmod(unit, i, n) == 1)
    assert periods == {395: 395, 413: 59, 4025: 7}
    product = prod(numbers.values())
    y = gmp.powmod(3, a // 2, product)
    for v in (*range(1, 801, 2), lcm(*periods.values())):
        actual = gmp.gcd(product, gmp.powmod(y, v, product) + 1)
        expected = prod(numbers[h] for h, d in periods.items() if v % d == 0)
        assert actual == expected
    print("Geometric periods and simultaneous maximum", periods, lcm(*periods.values()))


def step(m):
    # Evaluate the polynomial with shifts since the parameter is a power of two.
    value = gmp.mpz(0)
    for coefficient in COEFFS[:-1]:
        value = (value << (2 * m)) + coefficient
    value <<= 2 * m - 2
    assert gmp.bit_scan1(value) == 8 * m and value % 3 == 2
    return value


def sieve_primes():
    odd = np.ones(SIZE // 2, dtype=bool)
    odd[0] = False
    for p in range(3, isqrt(SIZE) + 1, 2):
        if odd[p // 2]:
            odd[p * p // 2 :: p] = False
    primes = 2 * np.flatnonzero(odd) + 1
    assert primes[0] == 3 and len(primes) + 1 == 3957809
    return primes[1:]


def power_two(exponent, primes):
    t = np.ones_like(primes)
    for bit in bin(exponent)[2:]:
        t = t * t % primes
        if bit == "1":
            t = 2 * t % primes
    assert int(t[-1]) == pow(2, exponent, int(primes[-1]))
    return t


def diagonal_residues(primes):
    """Return 4A modulo each p. At p < 2^26 all intermediate products fit int64."""
    t = power_two(2 * M, primes)
    value = 0
    for coefficient in COEFFS[:-1]:
        value = (value + coefficient) * t % primes
    # Independent norm coordinates before any modular division.
    a = ((t * (t + 4) % primes - 1) * t - 1) % primes
    b = ((t * (t + 7) % primes - 2) * t % primes) * ((primes + 1) // 2) % primes
    y = (a * a + 2 * b * b) % primes
    z = ((a + b) ** 2 - 3 * b * b) % primes
    assert np.array_equal(value, (4 * (2 * y * y - z * z - 1)) % primes)
    return value


def sparse_residues(primes):
    base = power_two(S, primes)
    value = power_two(3 * S - 64, primes)
    assert np.all((value * power_two(64, primes) - (base * base % primes) * base) % primes == 0)
    return 4 * (value + base) % primes


def marked(primes, value):
    """Find indices i at which p divides 1 + (6i+5) A."""
    keep = value != 0
    p, four_a = primes[keep], value[keep]
    divisor = 6 * four_a % p
    inv = np.ones_like(p)
    for bit in range(SIZE.bit_length() - 2, -1, -1):
        inv = inv * inv % p
        inv = np.where(((p - 2) >> bit) & 1, inv * divisor % p, inv)
    root = -(4 + 5 * four_a) * inv % p
    assert np.all((4 + (6 * root + 5) * four_a) % p == 0)
    return p, root


def survivor_mask(primes, residues, expected):
    live = np.ones(SIZE, dtype=bool)
    ignored = covered = 0
    for start in range(0, len(primes), CHUNK):
        segment = primes[start : start + CHUNK]
        p, root = marked(segment, residues(segment))
        ignored += len(segment) - len(p)
        covered += int((1 + (SIZE - 1 - root) // p).sum())
        for modulus, first in zip(p.tolist(), root.tolist(), strict=True):
            live[first::modulus] = False
    count = int(live.sum())
    digest = sha256(np.packbits(live, bitorder="little")).hexdigest()
    print("Tested positions, live, primes dividing A, incidences", SIZE, count, ignored, covered)
    print("Packed mask SHA-256", digest)
    assert digest == expected
    lo, hi = np.flatnonzero(live)[[0, -1]]
    print("First and last h", 6 * int(lo) + 5, 6 * int(hi) + 5)
    return live


def sieve(primes, residues, expected):
    return int(survivor_mask(primes, residues, expected).sum())


def sizes(a, check):
    for h in (5, 6 * SIZE - 1):
        n = 1 + h * a
        top = n.bit_length() - 120
        leading = arb(int(n >> top), 1)
        digits = 1 + int(
            ((leading.log() + top * arb(2).log()) / arb(10).log()).floor().unique_fmpz()
        )
        assert digits > 100_000_000
        print("h, bits, digits, exponent weight", h, n.bit_length(), digits, n.bit_count() - 1)
    print(
        "A bits, weight, digest",
        a.bit_length(),
        a.bit_count(),
        sha256(a.to_bytes((a.bit_length() + 7) // 8, "little")).hexdigest(),
    )
    print("Squares for shared main exponent, supplied witness", a.bit_length() - 2, check)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    ctx.threads = 1
    ctx.prec = 150
    start = process_time()
    identities()
    controls()
    geometric()
    assert M >= 64 + 4 * (6 * SIZE - 1).bit_length()
    primes = sieve_primes()
    boost = log(3.0) - float(np.log1p(-1.0 / primes).sum())
    rate = np.exp(boost) / (332192837 * log(2))
    print("Rough-density heuristic per survivor", rate)
    tests = ceil(-log(2) / log1p(-rate))
    print("50% model tests, seconds available each", tests, 365 * 86400 / tests)
    sizes(step(M), 7 * M - 1)
    count = sieve(
        primes,
        diagonal_residues,
        "96505895c17c0c4de78e19109f8f95b62fc085353d235533ccc87baab357914d",
    )
    print("Model chance", -expm1(count * log1p(-rate)))
    sizes((gmp.mpz(1) << (3 * S - 64)) + (gmp.mpz(1) << S), sparse_depth(S) - 1)
    count = sieve(primes, sparse_residues, SPARSE_DIGEST)
    print("Model chance", -expm1(count * log1p(-rate)))
    print("CPU seconds", process_time() - start)
