"""Specialize odd midpoint sections to the surviving positions and check their degree."""

from fractions import Fraction
from hashlib import sha256
from itertools import pairwise
from math import isqrt
from time import process_time

import numpy as np
from flint import ctx, fmpz, nmod_poly

from grid_parallel_pelldiskendpoint import substitute
from grid_parallel_pelldisklog import series, triangular_series
from grid_parallel_pelldisklowlog import direct_masks, scalar_tower, square_root
from grid_parallel_pelldiskmid import WIDTH, ZERO_BOUND, M
from grid_strip_holdout import small_primes


def lifts(q, p, count):
    """Hits of p, p², ... on 1 + (2i+1)2^q; higher roots refine previous ones."""
    modulus = p
    roots = []
    while True:
        root = -(1 + pow(2, -q, modulus)) * pow(2, -1, modulus) % modulus
        if root >= count:
            break
        assert (1 + (2 * root + 1) * pow(2, q, modulus)) % modulus == 0
        roots.append((root, modulus))
        modulus *= p
    return roots


def rule_out_squares(q, count, table):
    """For every p=1 mod 8 hit find a small modulus where p*N is nonsquare."""
    tests = []
    for r in small_primes(317):
        if r <= 2:
            continue
        residues = np.zeros(r, dtype=bool)
        residues[np.arange(r) ** 2 % r] = True
        tests.append((r, pow(2, q, r), residues))
    checked = max_test = 0
    for row in table:
        root, p = row[0]
        if p % 8 != 1:
            continue
        width = 1 << 18
        for first in range(root, count, width * p):
            hits = np.arange(first, min(first + width * p, count), p, dtype=np.int64)
            checked += len(hits)
            for r, b, residues in tests:
                x = (p % r) * (1 + b * (2 * hits + 1)) % r
                hits = hits[residues[x]]
                if not len(hits):
                    max_test = max(max_test, r)
                    break
            assert not len(hits)
    if q == M:
        assert (checked, max_test) == (84660932, 137)
        print("Square exclusions, largest test", checked, max_test)


def masks(count, table):
    """Yield one page at a time with marks impossible at odd valuations."""
    page = 1 << 20
    for base in range(0, count, page):
        length = min(page, count - base)
        keep = bytearray([1]) * length
        for row in table:
            root, p = row[0]
            start = (root - base) % p
            if start >= length:
                continue
            if len(row) > 1:
                square = p * p
                first = (row[1][0] - base) % square
                old = keep[first::square]
            keep[start::p] = bytes((length - 1 - start) // p + 1)
            for exponent, (residue, modulus) in enumerate(row[1:], 2):
                start = (residue - base) % modulus
                if start >= length:
                    break
                if exponent % 2:
                    keep[start::modulus] = bytes((length - 1 - start) // modulus + 1)
                else:
                    keep[start::modulus] = old[
                        (start - first) // square :: modulus // square
                    ]
        yield np.frombuffer(keep, dtype=np.uint8)


def unit_count(h, k):
    """Use shifts of parity opposite h, and the initial gap of each zero section."""
    parity = 1 - h % 2
    return max(0, 1 + (h + k.bit_length() - 2 - 2 * parity) // 4)


def prize():
    count = 2 * WIDTH - 1
    table = [lifts(M, p, count) for p in small_primes(ZERO_BOUND) if p > 2]
    assert all(table)
    rule_out_squares(M, count, table)
    totals = np.zeros(4, dtype=np.int64)
    digest = sha256()
    base = 0
    raw_queries = 0
    for page in masks(count, table):
        digest.update(np.packbits(page, bitorder="little"))
        totals += [int(page[offset::4].sum()) for offset in range(4)]
        pos = 0
        while pos < len(page):
            k = 2 * (base + pos) + 1
            stop = min(len(page), (1 << (k.bit_length() - 1)) - base)
            raw_queries += int(page[pos:stop].sum()) * unit_count(M - 3, k)
            pos = stop
        base += len(page)
    assert base == count
    print("Odd-k lanes and total", *totals, totals.sum())
    print("Unit positions after the initial-gap test", raw_queries)
    print("Mask SHA-256", digest.hexdigest())
    assert tuple(totals) == (8378695, 8380755, 8380255, 8381138)
    assert raw_queries == 2783845957442596
    assert (
        digest.hexdigest()
        == "70dbd33738b248a7213d18b21db2832b6a223ff7893d55876d0d3e86c0278087"
    )


def recover(indices, bits, residue):
    """Given only selected lane inputs, recover the missing ones and all outputs."""
    size = 1 << (len(indices) - 1).bit_length()
    delta = series((i * i for i in range(1, isqrt(size - 1) + 1, 2)), size)
    unit = triangular_series(size).pow_trunc(residue, size)
    positions = iter(bits)
    output = [0] * len(indices)

    def solve(start, length, carry):
        if start >= len(indices):
            return nmod_poly([], 2)
        if length == 1:
            known = int(carry[0])
            coefficient = next(positions) if indices[start] else known
            output[start] = coefficient ^ known
            return nmod_poly([coefficient], 2)
        half = length // 2
        left = solve(start, half, carry.truncate(half))
        image = substitute(left, delta.truncate(length), length)
        injected = unit.truncate(length).mul_low(image, length)
        right = solve(start + half, half, (carry + injected).right_shift(half))
        return left + right.left_shift(half)

    restored = solve(0, size, nmod_poly([], 2))
    assert next(positions, None) is None
    return restored, output


def reduced():
    totals = np.zeros(5, dtype=np.int64)
    for q, width, bound in (
        (8, 15, 13),
        (9, 31, 127),
        (10, 63, 31),
        (11, 32, 255),
        (12, 32, 255),
        (14, 16, 61),
    ):
        count = 2 * width - 1
        k = 1 << (q - 3)
        length = (2 * count - 1) * k + 1
        marks = direct_masks(length)
        _, tower = scalar_tower(1 << (length - 1).bit_length())
        f = series((4**i for i in range(isqrt(length - 1).bit_length())), length)
        product = f.mul_low(tower[0], length)
        inputs = [int(product[(2 * i + 1) * k]) for i in range(count)]
        h = q - 3
        assert 2 * count - 1 < 2 * k - 1
        for i, expected in enumerate(inputs):
            odd = 2 * i + 1
            parity = 1 - h % 2
            value = 0
            for j in range(unit_count(h, odd)):
                value ^= int(tower[0][k * odd - (1 << (2 * j + parity))])
            assert value == expected
        table = [
            row for p in small_primes(bound) if p > 2 and (row := lifts(q, p, count))
        ]
        rule_out_squares(q, count, table)
        eligible = list(next(masks(count, table)))
        decoded = [None] * count
        for offset in range(4):
            active = eligible[offset::4]
            lane = inputs[offset::4]
            samples = [x for x, keep in zip(lane, active, strict=True) if keep]
            restored, result = recover(active, samples, 2 * offset + 1)
            assert [int(restored[i]) for i in range(len(lane))] == lane
            decoded[offset::4] = result
        prime_count = 0
        for i, bit in enumerate(decoded):
            n = 1 + ((2 * i + 1) << q)
            assert isqrt(n) ** 2 != n
            keep = True
            for p in small_primes(bound):
                cofactor = n
                valuation = 0
                while cofactor % p == 0:
                    valuation += 1
                    cofactor //= p
                if valuation % 2:
                    keep = False
                    break
            assert keep == eligible[i]
            prime = int(fmpz(n).is_prime())
            prime_count += prime
            assert bit == marks[(2 * i + 1) * k].bit_count() % 2 and prime <= bit
            if not eligible[i]:
                assert not bit
        totals += (
            count,
            sum(map(int, eligible)),
            sum(decoded),
            prime_count,
            sum(b for b, e in zip(inputs, eligible, strict=True) if not e),
        )
    print("Reduced positions, samples, marks, primes, omitted input ones", *totals)
    assert tuple(totals) == (372, 116, 85, 65, 106)


FACTORS = [f for f in range(1, 602, 2) if f % 17]


def circle_cover():
    """Compute the exact exceptional set for simultaneous multiplication by FACTORS."""
    lo, hi = Fraction(7, 100), Fraction(12, 100)
    half = Fraction(1, 2)
    ranges = [(Fraction(0), half)]
    for f in FACTORS:
        allowed = []
        for left, right in ranges:
            for i in range(int(left * f) - 1, int(right * f) + 2):
                for a, b in ((i - lo, i + lo), (i + hi, i + 1 - hi)):
                    x, y = max(left, a / f), min(right, b / f)
                    if x <= y:
                        allowed.append((x, y))
        ranges = allowed
    centers = [((a + b) / 2).limit_denominator(24) for a, b in ranges]
    assert len(centers) == 36
    for center, (left, right) in zip(centers, ranges, strict=True):
        assert center - Fraction(1, 1400) < left <= right < center + Fraction(1, 1400)
        assert abs(3 * center - round(3 * center)) in centers
        # The only folds of x -> ||3x|| occur at multiples of 1/6.
        for i in range(4):
            assert center == Fraction(i, 6) or abs(center - Fraction(i, 6)) > Fraction(
                1, 1400
            )
    assert min(b - a for a, b in pairwise(centers)) == Fraction(1, 330)
    print("Non-hit intervals", len(ranges))


def witness(h, residue):
    size = 1 << (h - 1)
    root = square_root(17, h + 2)
    assert root % 4 == 1 and (root**2 - 17) % (64 * size) == 0
    power = 1
    while True:
        for f in FACTORS:
            u = f * power
            if u % 4 != residue:
                u = -u
            x = u * root % (32 * size)
            if 7 * 32 * size < 100 * abs(x - 8 * size) < 12 * 32 * size:
                b = 4 * size - abs(x - 8 * size)
                n = 17 * u * u
                degree, rem = divmod(n - b * b, 8 * size)
                assert u % 17 and not rem
                assert n < 8 * size * min(b, 2 * size - b)
                exponent = degree - 1 - 2 * (size - 1 - (b - 1) // 2)
                assert exponent % 8 == 2 * residue
                return u
        assert power**2 < size
        power *= 3


def degree_witnesses():
    """Verify both conjugate derivative witnesses at each tested height."""
    circle_cover()
    assert 17 * 1803**2 * 100 < 16 * 8 * 2**26
    small = [(witness(h, 1), witness(h, 3)) for h in range(22, 27)]
    print("Signed witnesses h=22..26", small)
    largest = max(abs(witness(h, c)) for h in range(27, 257) for c in (1, 3))
    print("Both witnesses h=27..256, largest multiplier", largest)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    degree_witnesses()
    reduced()
    prize()
    print("CPU seconds", process_time() - start)
