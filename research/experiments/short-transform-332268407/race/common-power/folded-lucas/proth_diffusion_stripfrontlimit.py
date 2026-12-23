"""Certificates limiting linear combinations of dyadic upper weight cuts."""

from collections import Counter
from fractions import Fraction
from functools import cache
from math import factorial, gcd, prod
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_bands import monomials
from proth_diffusion_bridge import L
from proth_diffusion_recode import combine
from proth_diffusion_shiftfree import PRIMES
from proth_diffusion_stripfront import inverse_h, series
from proth_diffusion_stripfrontcheck import inverse_height_series
from proth_eta import EXPONENT

FIRST = 4
LAST = 11
TARGET = (1, 464, 4)
SAVED = sorted(PRIMES)


@cache
def residues(d):
    return [(p, pow(2, EXPONENT - d, p)) for p in SAVED]


def survives(b, n, d):
    return gcd(b, n) == 1 and all((b * b + n * r) % p for p, r in residues(d))


@cache
def quotients():
    size = 8 * (1 << LAST) + 1
    inverse = inverse_h(1, size)
    return {b: series(inverse, 1, b, size) for b in (1, 31, 33, 63)}


def coefficient_row(b, n, d):
    """All heights at a=1 for each of the eight cuts, in disjoint bit fields."""
    assert (d == FIRST and n % 8 == 0) or (d > FIRST and n % 16 == 8)
    assert n >= 8 * (1 << d) and gcd(b, n) == 1
    result = 0
    quotient = quotients()[b]
    for depth in range(d, LAST + 1):
        stride = 1 << (depth - 3)
        shift = (n // 8) << (depth - d)
        minimum = (shift + stride - 1) // stride
        for h in range(minimum, 65):
            if (quotient >> (h * stride - shift)) & 1:
                result |= 1 << (64 * (depth - FIRST) + h - 1)
    return result


def replay_dependence(labels):
    """Sum the selected numerators at each depth before dividing by H_1."""
    inverse = inverse_height_series(1, (8 << LAST) + 1)
    for depth in range(FIRST, LAST + 1):
        stride = 1 << (depth - 3)
        size = 64 * stride + 1
        numerator = 0
        for b, n, d in labels:
            scaled = n * (1 << depth)
            if scaled % (8 << d):
                continue
            first = (b - 1) // 2 + scaled // (8 << d)
            for i in range(first, size, b):
                numerator ^= 1 << i
        answer = combine(inverse << i for i in monomials(numerator))
        assert not any((answer >> i) & 1 for i in range(stride, size, stride))


def finite_certificate():
    """Obtain a dependence among the uncleared label rows, then replay it."""
    basis = {}
    keys = []
    for b in (1, 31, 33, 63):
        for d in range(FIRST, 9):
            scale = 1 << d
            step = 8 if d == FIRST else 16
            for n in range(64 * scale + 8 - step, 8 * scale - 1, -step):
                key = b, n, d
                if key == TARGET or not survives(*key):
                    continue
                row = coefficient_row(*key)
                proof = 1 << len(keys)
                while row:
                    pivot = row.bit_length() - 1
                    if pivot not in basis:
                        basis[pivot] = row, proof
                        keys.append(key)
                        break
                    other, witness = basis[pivot]
                    row ^= other
                    proof ^= witness
            row = coefficient_row(*TARGET)
            proof = 0
            while row and row.bit_length() - 1 in basis:
                other, witness = basis[row.bit_length() - 1]
                row ^= other
                proof ^= witness
            if not row:
                used = [keys[i] for i in monomials(proof)]
                assert len(used) == 186 and len(basis) == 425
                assert combine(
                    coefficient_row(*item) for item in used
                ) == coefficient_row(*TARGET)
                assert all(survives(*item) and item != TARGET for item in used)
                replay_dependence([TARGET, *used])
                print(
                    "Basis, dependence length, labels by depth",
                    len(basis),
                    len(used),
                    sorted(Counter(k[2] for k in used).items()),
                )
                return
    raise AssertionError("No dependence recovered")


def leading_label(d, a, h):
    scale = 1 << d
    for u in range(257):
        b = h * scale // 4 - a - 32 * u
        if b <= 0:
            break
        n = 8 * a + 128 * u
        if survives(b, n, d):
            assert b % 32 == 32 - a and n % 16 == 8 and n + 4 * b == h * scale + 4 * a
            return u
    raise AssertionError((d, a, h))


def intermediate_depths():
    trials = [
        leading_label(d, a, h)
        for d in range(12, 100)
        for a in range(1, 16, 2)
        for h in range(1, 65)
    ]
    assert len(trials) == 45056
    print("Intermediate triples, largest u", len(trials), max(trials))


def fixed_sieve():
    # Bounds for each surviving progression modulo the first fifteen primes.
    small = SAVED[:15]
    period = prod(small)
    assert small[-1] == 53 and period < 2**64
    assert prod(Fraction(p - 2, p) for p in small) > Fraction(49, 1000)
    tail = sum(Fraction(2, p) for p in SAVED[15:])
    assert tail < Fraction(949, 1000)
    assert (2**91 - 1) // period > 2**26
    assert Fraction(949, 1000) + Fraction(1, 53) + Fraction(
        100 + 740, 2**26
    ) < Fraction(97, 100)
    assert Fraction(49, 1000) * Fraction(3, 100) > Fraction(1, 1024)
    print("CRT period, remaining primes", period, len(SAVED) - len(small))


def large_sieve():
    # Strict rational checks for the elementary exponential and logarithm bounds.
    k = 1400001
    log_two = Fraction(694, 1000)
    assert sum(log_two**i / factorial(i) for i in range(9)) > 2
    low = sum(Fraction(1, factorial(i)) for i in range(9))
    assert low > Fraction(2718, 1000)
    assert low + Fraction(10, 9 * factorial(9)) < Fraction(87, 32)
    assert Fraction(2718, 1000) ** 29 > (1 + 2 * (k + 1) * log_two) ** 2
    assert Fraction(87, 118) < Fraction(3, 4)
    assert Fraction(32, 87) ** 33 - Fraction(3, 4) ** 118 > Fraction(1, 2**49)
    error = 117 * (k + 2)
    assert L + 6 < 2**28 and error < L - 60
    print(
        "Log2 of prime budget, CRT error exponent, survivor exponent at d=L",
        k - 1,
        error,
        L - 59,
    )


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    assert len(set(SAVED)) == len(SAVED) == 383 and all(
        p > 2 and fmpz(p).is_prime() for p in SAVED
    )
    finite_certificate()
    intermediate_depths()
    fixed_sieve()
    large_sieve()
    print("CPU seconds", round(process_time() - start, 4))
