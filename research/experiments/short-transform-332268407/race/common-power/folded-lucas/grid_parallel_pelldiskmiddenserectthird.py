"""Signed ternary test via two differentiated Jacobi products."""

from math import comb, factorial, isqrt
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz, nmod_poly

from grid_parallel_pelldiskmiddenserectangle import A, B
from grid_parallel_pelldiskmiddenserecttrit import (
    coordinates,
    digits,
    first_nonzero,
    multiply,
    sign,
    test_set,
)


def product(left, right, length):
    return left.mul_low(right, length)


def jacobi(r, length, modulus):
    """The two progressions in a Jacobi product and its logarithmic derivative."""
    theta, derivative = [0] * length, [0] * length
    theta[0] = 1
    derivative[0] = 2 * r
    for i in range(50, length, 50):
        for j in range(length - 1, i - 1, -1):
            theta[j] = (theta[j] - theta[j - i]) % modulus
    for direction in (-1, 1):
        for i in range(25 + 10 * r * direction, length, 50):
            for j in range(length - 1, i - 1, -1):
                theta[j] = (theta[j] + theta[j - i]) % modulus
            value = 10 * direction
            for j in range(i, length, i):
                derivative[j] = (derivative[j] + value) % modulus
                value = -value
    weighted = product(
        nmod_poly(theta, modulus), nmod_poly(derivative, modulus), length
    )
    return weighted.left_shift(r * r).truncate(length)


def products():
    length = 4097
    modulus = 3**5
    bound = isqrt(length - 1)
    first = [0] * length
    for j in range(-bound, bound + 1):
        pos = j * (3 * j + 1)
        if pos < length:
            first[pos] += 1
    start = process_time()
    jac = jacobi(1, length, modulus) - jacobi(2, length, modulus)
    lifted = product(nmod_poly(first, modulus), jac, length)
    elapsed = process_time() - start
    direct = [0] * length
    theta = [1] + [0] * (length - 1)
    euler = [1] + [0] * (length - 1)
    for u in range(1, bound + 1):
        theta[u * u] = 2
        direct[u * u] = (2 * u * sign(2 * u)) % modulus
        for m in (-u, u):
            k = m * (3 * m - 1) // 2
            if k < length:
                euler[k] = 1 if m % 2 == 0 else 2
    assert jac == nmod_poly(direct, modulus)
    base = nmod_poly(euler, 3)
    reduced = product(product(base, base, length), nmod_poly(theta, 3), length)
    assert reduced == nmod_poly(first, 3)
    assert lifted == product(
        nmod_poly(first, modulus), nmod_poly(direct, modulus), length
    )
    for u in range(1, bound + 1):
        if 2 * u % 5 in (2, 3):
            total = sum(sign(y) * y for y in coordinates(2 * u))
            assert int(lifted[u * u]) == total % modulus
    print("Jacobi coefficients, modulus, CPU ms", length, modulus, 1000 * elapsed)


def valuation(value):
    assert value != 0
    s = 0
    while value % 3 == 0:
        s += 1
        value //= 3
    return s


def hasse(ys, m):
    """Expand the centered polynomial directly, reducing exponents modulo 3^m."""
    q = 3**m
    polynomial = [0] * q
    for y in ys:
        for v in (y, -y):
            exponent = (v + q // 2) % q
            for k in range(exponent + 1):
                polynomial[k] = (polynomial[k] + sign(v) * comb(exponent, k)) % 3
    assert [2 * polynomial[3**i] % 3 for i in range(m)] == digits(ys, m)
    if len(ys) % 6 in (1, 5):
        s = first_nonzero(digits(ys, m))
        assert first_nonzero(polynomial) == (None if s is None else 3**s)


def panels():
    reduced = test_set(2**15, 0) + test_set(2**15, 2)
    reduced.append((849852, 4))
    samples = []
    marked = 0
    for t, m in reduced:
        ys = coordinates(t)
        hasse(ys, m)
        scalar = sum(sign(y) * y for y in ys)
        prime = bool(fmpz(1 + 3 * t * t).is_prime())
        good_count = len(ys) % 6 in (1, 5)
        assert (good_count and scalar % 3**m == 0) == prime
        marked += prime
        if good_count and not prime:
            assert valuation(scalar) == first_nonzero(digits(ys, m))
        samples.append((ys, m))
    print("Centered expansions, primes", len(reduced), marked)
    for name, read in (
        ("signed digits", lambda ys, m: not any(digits(ys, m))),
        ("integer", lambda ys, m: sum(sign(y) * y for y in ys) % 3**m == 0),
    ):
        timings = []
        for _ in range(11):
            start = process_time()
            hits = sum(read(ys, m) for ys, m in samples if len(ys) % 6 in (1, 5))
            timings.append(process_time() - start)
            assert hits == marked
        print(
            name, "CPU microseconds after enumeration", round(median(timings) * 1e6, 2)
        )


def counterexample():
    t, m = 10_509_311_201_292, 9
    p = 7_042_845_382_719_148_153
    n = 1 + 3 * t * t
    assert n == 19**6 * p < 3 ** (6 * m + 3) and fmpz(p).is_prime()
    assert t % 3**m == 0 and t % 5 in (2, 3)
    powers = [(1, 0)]
    for _ in range(6):
        powers.append(multiply(powers[-1], (4, 1)))
    a, b = powers[-1]
    pi = ((a + 3 * t * b) // 19**6, (t * a - b) // 19**6)
    assert multiply(pi, (a, b)) == (1, t)
    ys = []
    for j, (u, v) in enumerate(powers):
        x, y = multiply(multiply(pi, powers[6 - j]), (u, -v))
        assert x * x + 3 * y * y == n
        ys.append(abs(y))
    assert len(set(ys)) == 7
    layers = [
        sum(sign(y) * (y // 3**j) for y in ys if y % 3**j == 0) % 3 for j in range(m)
    ]
    scalar = sum(sign(y) * y for y in ys)
    assert not any(layers)
    assert first_nonzero(digits(ys, m)) == valuation(scalar) == 2
    print("Seven ordinates", ys)
    print("Signed trits, shells, scalar", digits(ys, m), layers, scalar)


def bounds():
    p, ell = 1_100_285_613_073, 2**61 - 45
    assert fmpz(p).is_prime() and p % 360 == 73 and 2**40 < p < 2**41
    assert p == 1_048_945**2 + 3 * 4**2
    assert fmpz(ell).is_prime() and ell % 3 == 2 and ell != p
    assert 28**256 * 2**41 < factorial(256) and 8 + 40 * 255 + 41 < 11000
    log3 = arb(3).log() / arb(2).log()
    assert A - 3 + (B - 1) * log3 > 332_192_808
    print("Bits for 3^m", 34_940_628 * log3)
    for h, depth in ((0, 302000), (50_000_000, 29000)):
        assert depth * 45 < 2**60
        norm_bits = 41 + 6 * (h + 183 * depth + 59 + 11001)
        assert norm_bits + 1 < 332_192_808
        print(
            "Cut, depth, norm bits, rank exponent above",
            h,
            depth,
            norm_bits,
            61 * depth - 1,
        )


def reduced_rank():
    p, ell, h, radix = 73, 11, 3, 2187
    modulus = 24 * h * radix
    columns = [15 * ell * c for c in range(ell)]
    roots = {pow(u, 6, modulus): u for u in range(1, modulus, 2)}
    for diagonal in columns:
        target = (1 + 24 * h * diagonal) * pow(p * ell**6, -1, modulus) % modulus
        root = roots[target]
        u = next(
            ell * k
            for k in range(root, root + 10 * modulus, modulus)
            if k % p and ell * k % 5 == 1
        )
        row, remainder = divmod(p * u**6 - 1, modulus)
        assert remainder == 24 * h * diagonal
        # Enumerate the diagonal ideals by multiplying generators of each split prime.
        generators = [(5, 4)]
        for prime, exponent in fmpz(u).factor():
            q = int(prime)
            if q % 3 == 2:
                generators = [
                    (x * q ** (3 * exponent), y * q ** (3 * exponent))
                    for x, y in generators
                ]
                continue
            y = next(
                v
                for v in range(1, isqrt(q // 3) + 1)
                if isqrt(q - 3 * v * v) ** 2 == q - 3 * v * v
            )
            x = isqrt(q - 3 * y * y)
            powers = [(1, 0)]
            for _ in range(6 * exponent):
                powers.append(multiply(powers[-1], (x, y)))
            choices = [
                multiply(z, (a, -b)) for z, (a, b) in zip(powers, reversed(powers))
            ]
            generators = [multiply(g, c) for g in generators for c in choices]
        assert all(x * x + 3 * y * y == p * u**6 for x, y in generators)
        assert len(generators) % 6 == 1
        assert sum(sign(y) * y for x, y in generators) % 3
        for j in columns:
            n = 1 + 24 * h * (j + radix * row)
            assert n % 120 == 73
            if j != diagonal:
                assert n % ell == 0 and n % (ell * ell) != 0
    print("Reduced nonsingular minor", ell, "by", ell)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 128
    ctx.threads = 1
    start = process_time()
    products()
    panels()
    counterexample()
    bounds()
    reduced_rank()
    print("CPU seconds", process_time() - start)
