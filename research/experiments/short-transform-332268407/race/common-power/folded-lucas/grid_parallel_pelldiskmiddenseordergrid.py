"""One generalized Fermat product, count and direct two-hit decoding."""

from itertools import combinations
from math import comb, gcd, isqrt, prod
from random import Random

from flint import arb, ctx, fmpz

from grid_parallel_pelldiskmiddensejointtest import WRITES

K = 1 << 14
WIDTH = 126
MASK = 1 << WIDTH
SHIFT = 1 << 32
DELTA = pow(1 + (1 << 18), K, MASK) - 1
HEIGHT = 150
A = (332_192_810 + K - 1) // K - 15 * HEIGHT


def factors():
    bases = []
    for j in range(31):
        low = pow(1 + (1 << 18), 1 << j, 1 << 112)
        base = (1 << HEIGHT) + low
        if base % 3 == 0:
            base += 1 << 112
        assert base % 3 and (1 << HEIGHT) < base < (1 << HEIGHT) + (1 << 113)
        assert pow(base, K, MASK) == pow(1 + DELTA, 1 << j, MASK)
        bases.append(base)
    return bases


def decode(word):
    count = word % SHIFT
    if count > 2:
        return count, None
    unit = DELTA // SHIFT
    assert unit % 2
    total = ((word - count) // SHIFT * pow(unit, -1, SHIFT)) % SHIFT
    if count < 2:
        return count, [total] if count else []
    known = 2 + DELTA * total + DELTA**2 * comb(total, 2) + DELTA**3 * comb(total, 3)
    difference = (known - word) % MASK
    assert difference % SHIFT**2 == 0
    coefficient = unit**2 * (1 + DELTA // 2 * (total - 2))
    pair = (difference // SHIFT**2 * pow(coefficient, -1, 1 << 62)) % (1 << 62)
    distance = isqrt(total**2 - 4 * pair)
    assert distance**2 == total**2 - 4 * pair
    return 2, [(total - distance) // 2, (total + distance) // 2]


def parameters():
    bases = factors()
    q = A * K
    assert 31 * K < 1 << 36
    exponent_bits = q + 31 * HEIGHT * K
    count = comb(31, 15)
    assert count < SHIFT
    for group in (sorted(bases)[:15], sorted(bases)[-15:]):
        d = prod(group)
        assert d < 1 << (A - 1)
        digits = (arb(d).log() / arb(10).log() + A * arb(2).log() / arb(10).log()) * K
        assert digits > 100_000_000
        print("Log10 endpoints", digits)
    print("A, q, count, exponent bits", A, q, count, exponent_bits)
    print("Minimum dense write-years", (exponent_bits - 1) * count * q / WRITES)
    rng = Random(1088)
    for n in (0, 1, 2, 3, 5, 31):
        for _ in range(100):
            selected = [rng.sample(range(31), 15) for _ in range(n)]
            labels = sorted(sum(1 << i for i in indices) for indices in selected)
            word = (
                sum(
                    pow(prod(bases[i] for i in indices), K, MASK)
                    for indices in selected
                )
                % MASK
            )
            assert decode(word) == (n, labels if n <= 2 else None)
    print("Full-format synthetic masks", 600)


def controls():
    total = primes = mixed = 0
    for values in ((1, 5, 7, 11, 13), (1, 5, 11, 17, 19), (5, 7, 11, 13, 23)):
        for k in (4, 8):
            for a in range(10, 18):
                row = [1 + ((x * y << a) ** k) for x, y in combinations(values, 2)]
                assert all(n < 2 ** (2 * k * a) for n in row)
                power = prod(values) ** k << (k * a - 1)
                modulus = prod(row)
                expected = [n for n in row if fmpz(n).is_prime()]
                recovered = gcd(pow(3, power, modulus) + 1, modulus)
                assert recovered == prod(expected)
                assert all(
                    (pow(3, (n - 1) // 2, n) == n - 1) == (n in expected) for n in row
                )
                total += len(row)
                primes += len(expected)
                mixed += any(gcd(x, y) > 1 for x, y in combinations(row, 2))
    print("Reduced decisions, primes, rows with common divisors", total, primes, mixed)
    assert primes and mixed


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    parameters()
    controls()
