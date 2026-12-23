"""Test a simultaneous repeated-section jump for the first paired probes."""

from math import isqrt
from time import process_time

import gmpy2 as gmp
import numpy as np
from flint import ctx, fmpz

from grid_parallel_pelldiskmid import WIDTH, M
from grid_parallel_pelldiskmidtheta import RESIDUES, products
from grid_strip_holdout import small_primes

SIZE = 2048
LEVELS = 10
DEGREE = 10


def lane(r, sign):
    """Starting group position, multiplier and final 9-bit section for g=1."""
    digit = (r - 1) // 8
    t = (8 * digit - 224 - sign) % 15
    k = 256 * t + 224 + sign
    index, rem = divmod(2 * k - digit, 15)
    assert not rem and 0 <= index < 512
    return t, k, index


def repeated_products():
    """Check the section identity with actual theta products at manageable precision."""
    width = 16
    length = 16**2 * 512 * width
    sources = products(length)
    values = {}
    for r, coeffs in sources.items():
        digit = (r - 1) // 8
        for j in range(3):
            for sign in (-1, 1):
                _, k, index = lane(r, sign)
                strip = coeffs[index::512][:width]
                assert len(strip) == width
                for i, bit in enumerate(strip):
                    n = 1 + ((k + 3840 * i) << (4 * j + 4))
                    assert n % 120 == r
                    assert bit == sources[r][n // 120]
                values[j, sign, r] = strip
            coeffs = coeffs[digit::16]
    return values


def actual_marks(level, sign, size):
    """Compute the actual series at every coprime label by a cube-root sieve."""
    q = 4 * level + 4
    first = 1 + ((224 + sign) << q)
    step = 256 << q
    count = 15 * size
    remaining = [first + i * step for i in range(count)]
    cutoff = int(gmp.iroot(remaining[-1], 3)[0])
    marks = bytearray(count)
    for p in small_primes(cutoff):
        if p == 2:
            continue
        start = -first * pow(step, -1, p) % p
        for i in range(start, count, p):
            if not remaining[i]:
                continue
            part = remaining[i] // p
            exponent = 1
            while part % p == 0:
                part //= p
                exponent += 1
            if exponent % 2:
                marks[i] = int(exponent % 4 == 1 and gmp.is_square(part))
                remaining[i] = 0
            else:
                remaining[i] = part
    squares = 0
    for i, rest in enumerate(remaining):
        if not rest:
            continue
        n = first + i * step
        if n % 3 == 0 or n % 5 == 0:
            continue
        if gmp.is_square(n):
            # On the coprime square classes F_1 and F_49 count this form.
            squares += 1
            marks[i] = (
                sum(
                    gmp.is_square(n - 240 * y * y)
                    for y in range(1, isqrt((n - 1) // 240) + 1)
                )
                % 2
            )
        else:
            marks[i] = int(fmpz(rest).is_prime())
    return marks, squares


def binary_rank(rows):
    pivots = {}
    for row in rows:
        while row:
            col = row.bit_length() - 1
            if col not in pivots:
                pivots[col] = row
                break
            row ^= pivots[col]
    return len(pivots)


def finite_check(theta):
    vectors = []
    ones = 0
    squares = 0
    for j in range(LEVELS):
        for sign in (-1, 1):
            full, count = actual_marks(j, sign, SIZE)
            squares += count
            for r in RESIDUES:
                t, _, _ = lane(r, sign)
                raw = full[t::15]
                if (j, sign, r) in theta:
                    control = theta[j, sign, r]
                    assert raw[: len(control)] == control
                packed = np.packbits(np.frombuffer(raw, np.uint8), bitorder="little")
                bits = int.from_bytes(packed, "little")
                ones += bits.bit_count()
                vectors.append(bits)
    mask = (1 << SIZE) - 1
    rows = [(v << i) & mask for v in vectors for i in range(DEGREE + 1)]
    rank = binary_rank(rows)
    print(
        "Series, positions, marks, square controls",
        len(vectors),
        len(vectors) * SIZE,
        ones,
        squares,
    )
    print("Truncated columns and rank", len(rows), rank)
    assert ones == 47_207 and rank == len(rows)


def prize():
    depth, extra = divmod(M - 3, 4)
    assert (depth, extra) == (83048201, 1)
    assert 48 * 12**5 * 4 ** (3 + 14 + 24) < 2**106
    assert 4 * depth + 9 - 105 == 332192708
    seen = set()
    for sign in (-1, 1):
        for r in RESIDUES:
            start, k, _ = lane(r, sign)
            assert (1 + k * pow(2, M, 120)) % 120 == r
            assert 0 < 16 * k + 1 < 120 * 512
            seen.add(k)
            size = (WIDTH // 64 - 1 - start) // 15 + 1
            assert size in (139810, 139811)
    assert len(seen) == 16
    print(
        "Repeated levels, final binary digits, primitive source streams",
        depth,
        9,
        len(seen),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    prize()
    samples = repeated_products()
    print("Coefficients checked via repeated products", sum(map(len, samples.values())))
    finite_check(samples)
    print("CPU seconds", process_time() - start)
