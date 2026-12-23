"""Replay the Laurent interpolation certificate and check the parity identities."""

import json
from functools import cache
from math import comb, isqrt

from flint import nmod_mat


M = 332_192_808
ORDER = 25
SCALE = 10_000
CUTOFF = 2550
BREAKS = (3750, 4193, 4444, 4545, 4615, 4666, 4705, 4736, 4761, 4782, 4799, 4814, 4902)


def choose(value, degree):
    if value >= 0:
        return comb(value, degree)
    return (-1) ** degree * comb(degree - 1 - value, degree)


@cache
def evaluations(i, j):
    return [choose(i, b) * choose(j, c)
            for b in range(ORDER) for c in range(ORDER - b)]


def check_lattice():
    rows = ORDER * (ORDER + 1) // 2
    assert M % 3 == 0
    assert M * (4902 - (SCALE - 2 * CUTOFF)) > 30 * SCALE
    assert M * (3 * CUTOFF - 2 * 3750) > 35 * SCALE
    assert M * (4 * CUTOFF - SCALE) > 65 * SCALE
    assert comb(125, 24) < 2 ** 85
    assert rows ** rows * 2 ** (2 * 85 * rows) < 2 ** 60000
    assert 30_000 + 28 * 50 + 75 + (rows + 1).bit_length() < M // SCALE
    primes = (1_000_003, 1_000_033)
    for prime in primes:
        assert all(prime % n for n in range(2, isqrt(prime) + 1))

    certificates = []
    for lo, hi in zip(BREAKS, BREAKS[1:]):
        support = [(i, j) for i in range(76) for j in range(-25, 26)
                   if CUTOFF * i + SCALE * j >= 1
                   and min(lo * (ORDER - i), hi * (ORDER - i)) - SCALE * j >= 1]
        vectors = [evaluations(i, j) for i, j in support]
        assert all(abs(entry) < 2 ** 85 for row in vectors for entry in row)
        ranks = []
        for prime in primes:
            matrix = nmod_mat([[entry % prime for entry in row] for row in vectors], prime)
            ranks.append(matrix.rank())
        assert ranks == [rows, rows], (lo, hi, ranks)
        certificates.append([lo, hi, len(support), *ranks])

    cubes = [x ** 3 for x in range(1, 647, 2) if x ** 3 < 2 ** 28]
    assert 647 ** 3 > 2 ** 28 and len(cubes) == 323
    return {
        "m": M,
        "first_collapsed_class": (M * CUTOFF + SCALE - 1) // SCALE,
        "elementary_last_class": (M + 31) // 3,
        "exceptional_class": M // 3,
        "odd_cubes": len(cubes),
        "primes": primes,
        "intervals_lo_hi_support_ranks": certificates,
    }


def convolution(first, second, size):
    bits = sum(int(bit) << i for i, bit in enumerate(first))
    answer = 0
    for i, bit in enumerate(second):
        if bit:
            answer ^= bits << i
    return answer & ((1 << size) - 1)


def theta(level, size):
    result = bytearray(size)
    limit = isqrt(size // level) + 2
    for z in range(-limit, limit + 1):
        power = level * z ** 2 + z
        if power < size:
            result[power] ^= 1
    return result


def delta(scale, size):
    result = bytearray(size)
    for odd in range(1, isqrt((size - 1) // scale) + 1, 2):
        result[scale * odd ** 2] = 1
    return result


def oriented_block(level, size):
    period = 4 * level
    result = bytearray(size)
    for offset in (level + 1, 3 * level - 1):
        inverse = pow(offset, -1, period)
        for divisor in range(offset, period * size, period):
            start = (inverse * divisor - 1) // period
            if start >= size:
                break
            for index in range(start, size, divisor):
                result[index] ^= 1
    return result


def check_theta(size=2048):
    ones = 0
    for a in range(2, 8):
        level = 2 ** a
        block = oriented_block(level, size)
        ones += sum(block)
        x = bytearray(size)
        h = bytearray(size)
        for d in range(1, size, 2):
            if d % (2 * level) in (1, 2 * level - 1):
                for index in range(d, size, 2 * d):
                    x[index] ^= 1
            if d % (2 * level) in (level - 1, level + 1):
                for index in range(d, size, d):
                    h[index] ^= 1
        triple = convolution(delta(level // 4, size), delta(level // 2, size), size)
        rhs = convolution([(triple >> i) & 1 for i in range(size)], theta(level, size), size)
        assert convolution(block, x, size) == rhs
        if a >= 3:
            lhs = convolution(block[::2], delta(level // 8, size), size // 2)
            assert lhs == convolution(h, theta(2 * level, size), size // 2)
    return {"block_entries": 6 * size, "block_ones": ones, "even_section_entries": 5 * (size // 2)}


def check_divisors():
    checked = pairs = cubes = 0
    for m in range(10, 20):
        for u in range(1, 32, 2):
            n = 1 + (u << m)
            assert isqrt(n) ** 2 != n
            count = 1
            for d in range(3, isqrt(n) + 1, 2):
                if n % d:
                    continue
                count += 1
                pairs += 1
                signed = d if d % 4 == 1 else -d
                other = n // signed
                level = (signed - 1) & (1 - signed)
                assert level == (other - 1) & (1 - other)
                assert {signed % (4 * level), other % (4 * level)} == {level + 1, 3 * level + 1}
                assert d * level ** 2 <= 4 * n
                if u == ((signed - 1) // level) ** 3 and level ** 3 == 1 << m:
                    cubes += 1
            parity = 1
            for a in range(2, m - 1):
                level = 2 ** a
                if (level - 1) * level ** 2 > 4 * n:
                    break
                index = (n - 1) // (4 * level)
                for offset in (1 + level, 3 * level - 1):
                    inv = pow(offset, -1, 4 * level)
                    start = (offset * inv - 1) // (4 * level)
                    for step in range((index - start) // inv + 1):
                        parity ^= (index - start - step * inv) % (offset + 4 * level * step) == 0
            assert parity == count % 2, (m, u)
            checked += 1
    return {"nonsquares": checked, "nontrivial_pairs": pairs, "cube_examples": cubes}


if __name__ == "__main__":
    print(json.dumps({
        "certificate": check_lattice(),
        "theta": check_theta(),
        "direct": check_divisors(),
    }, indent=2))
