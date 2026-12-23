"""Finite ternary section obstructions at screened multiplicative addresses."""

from itertools import combinations
from math import gcd, isqrt, prod
from time import process_time

import numpy as np
from flint import fmpz

from grid_inspector_prune import prime_list
from grid_inspector_signedsmall import screening
from grid_inspector_union import ARCHIVE, VARIABLE, A, K


def surviving():
    base, factors, primes = screening(2_277_377)
    base = (base**2 % primes) ** 2 % primes
    factors = [(r**2 % primes) ** 2 % primes for r in factors]
    masks = []
    for size in range(5):
        for row in combinations(range(27), size):
            tmp = base
            for i in row:
                tmp = tmp * factors[i] % primes
            if not np.any(tmp == primes - 1):
                masks.append(sum(1 << i for i in row))
                if len(masks) == 1350:
                    return masks
    raise AssertionError("Insufficient surviving masks")


def diagonal_primes(masks):
    remaining = set(masks)
    covered = 0
    for mask in masks:
        covered |= mask
    assert covered == (1 << 27) - 1
    for c in range(2_277_377 + 24, 1 << 22, 24):
        if c % 24 != 17 or pow(c, 8, 17) != 16 or not fmpz(c).is_prime():
            continue
        allowed = sum(
            1 << i for i, r in enumerate(VARIABLE) if pow(r % c, (c - 1) // 2, c) == 1
        )
        remaining = {m for m in remaining if m & ~allowed}
        if not remaining:
            print("Largest diagonal prime", c)
            return
    raise AssertionError("Insufficient split primes")


def bounds():
    assert sum(ARCHIVE) == 83_048_202 and min(ARCHIVE) > K and len(ARCHIVE) == 14
    assert all(
        r % 3 == 2 and r == 1 + (17 * a << (K + 2 * i)) and a % 2 == 1
        for i, (a, r) in enumerate(zip(A, VARIABLE, strict=True))
    )
    assert all(
        pow(3, (r - 1) // 2, r) == r - 1 and (r - 1) >> K < 1 << K for r in VARIABLE
    )
    print("Bits of full fourth power", (prod(VARIABLE) ** 4).bit_length())
    assert len(prime_list(2**20)) == 82025
    b = 16 * max(r.bit_length() for r in VARIABLE)
    assert b == 36624
    for e, count, k in ((6, 1350, 380), (18, 440, 127)):
        assert e * k > K + 2 * 26 + 3
        assert e * 4 * (count - 1) < 2**16 - 2**16 // 3 - 2**16 // 17
        # z runs through multiples of 2^k with multiplier coprime to 51.
        odd = b + 22 + e * (k + 16) + 1 - (K + 2)
        total = (count - 1) * odd
        omega = 82025 + total // 20
        tbits = b + 2234 + total + 2 * omega + 8
        limit = 22 + e * tbits
        assert limit < 332_192_814
        print(
            "e, masks, divisor bits, product bits, t bits, label bits",
            e,
            count,
            odd,
            total,
            tbits,
            limit,
        )


def controls():
    # Three section streams on an explicit small prefix.
    for r in (1, 5**4, 17**4):
        for m in range(1, 11):
            index = r * m
            tri = {j * (j + 1) // 2 for j in range(isqrt(2 * index) + 1)}
            count = sum(index - t in tri for t in tri)
            n = 4 * index + 1
            by_squares = sum(
                isqrt(n - y * y) ** 2 == n - y * y and isqrt(n - y * y) > abs(y)
                for y in range(-isqrt(n), isqrt(n) + 1)
            )
            assert count == by_squares
    # Both low-digit signs agree, so take set bits first in each position.
    rows = [(17 * 1601) ** 4, 17**4, 1601**4, 1]
    c = next(p for a in range(2, 500, 3) if fmpz(p := 1 + 8 * a * rows[0]).is_prime())
    assert c % 24 == 17
    for e in (6, 18):
        hits = 0
        for i, r in enumerate(rows):
            for z in range(8, 200, 8):
                factors = []
                for prev in rows[:i]:
                    h = gcd(r, prev)
                    f = (r + (c * z**e - 1) * prev) // h
                    f //= f & -f
                    assert f % 4 == 3
                    factors.append(f)
                l = prod(factors)
                if gcd(l, 4 * r) == 1:
                    break
            else:
                raise AssertionError("No common lift")
            w = (1 - z) * pow(l, -1, 4 * r) % (4 * r)
            for j in range(100):
                t = z + l * (w + 4 * r * j)
                m = (c * t**e - 1) // (4 * r)
                if all(
                    gcd((1 + 4 * m * prev) // f, f) == 1
                    for prev, f in zip(rows[:i], factors, strict=True)
                ):
                    break
            else:
                raise AssertionError("No exact valuation")
            assert 1 + 4 * m * r == c * t**e
            for prev, f in zip(rows[:i], factors, strict=True):
                assert (1 + 4 * m * prev) % f == 0
                hits += 1
        print("Control exponent and off-diagonal hits", e, hits)


if __name__ == "__main__":
    start = process_time()
    bounds()
    controls()
    diagonal_primes(surviving())
    print("CPU seconds", round(process_time() - start, 3))
