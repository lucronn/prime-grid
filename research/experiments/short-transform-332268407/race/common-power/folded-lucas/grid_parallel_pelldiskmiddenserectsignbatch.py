"""Column and row scalar multiplication for the fixed-sign grid of prime candidates."""

from hashlib import sha256
from math import prod
from time import process_time

import numpy as np
from flint import arb, ctx
from gmpy2 import gcd, is_prime, jacobi, mpz, powmod

from grid_eisenstein_curve import add
from grid_parallel_pelldiskmiddenserectcurve import twice
from grid_parallel_pelldiskmiddenserectsign import MASK, ODD, ROWS, SHIFT, A, D, M


def seed(s):
    if s % 3:
        return -31, 288
    if s % 7:
        return 3, 1
    if s % 19:
        return 8, 1
    return 59, 1


# The smaller panels use X = T*s*q in place of A^D*(s*q)^M.
K = 208
C = 5 * 13 * 37 * 193
T = C << K
R = 3 * 7 * 19 * 163 * 257


def ladder(point, scalar, n):
    """Adjacent multiples via x-coordinate addition with a fixed difference."""
    a, b = point
    low = point
    high = twice(*point, n)
    for bit in bin(scalar)[3:]:
        x, z = low
        y, w = high
        u = x * w % n
        v = y * z % n
        den = (u - v) ** 2 % n
        top = (2 * (x * y % n) * (u + v) + 4 * (z * w % n) ** 2) % n
        joined = ((b * top - a * den) % n, b * den % n)
        if bit == "0":
            low, high = twice(*low, n), joined
        else:
            low, high = joined, twice(*high, n)
    return low


def pool(records):
    """Transpose projective pairs. Shared prime divisors may give (0,0)."""
    modulus = prod((n for n, point in records), start=mpz(1))
    x = sum((modulus // n) * point[0] for n, point in records) % modulus
    z = sum((modulus // n) * point[1] for n, point in records) % modulus
    return modulus, (x, z)


def batch(grid):
    """The four powers in the full construction become s, q, C and 2^(K-1)."""
    rows = {}
    for s, values in grid.items():
        modulus = prod(values.values(), start=mpz(1))
        x, z = ladder(seed(s), s, modulus)
        for q, n in values.items():
            rows.setdefault(q, []).append((n, (x % n, z % n)))
    full = []
    for q, values in rows.items():
        modulus, point = pool(values)
        full.append((modulus, ladder(point, q, modulus)))
    n, p = pool(full)
    u, v = ladder(p, C, n)
    for _ in range(K - 1):
        u, v = twice(u, v, n)
    assert n.bit_length() < 4 ** (K - 1)
    both = gcd(gcd(u, v), n)
    found = gcd(u * u - u * v + v * v, n)
    return found // both, both


def affine(x, p, a, b):
    """Independent group law after scaling to y^2=x^3+d^3."""
    t = a * pow(b, -1, p) % p
    d = (t**3 + 1) % p
    point = (d * t % p, d * d % p)
    assert (point[1] ** 2 - point[0] ** 3 - d**3) % p == 0
    q = None
    for bit in bin(x // 2)[2:]:
        q = add(q, q, p)
        if bit == "1":
            q = add(q, point, p)
    assert q == (x * d % p, 0), (a, b)


def check(columns, indices, expected):
    grid = {}
    good = []
    for s in columns:
        grid[s] = {}
        for j in indices:
            q = 1 + j * R
            x = T * s * q
            n = x * x - x + 1
            assert 2**K > (x >> K) ** 2 + (x >> K)
            assert x % 257 == 256
            a, b = seed(s)
            h = a * a - a * b + b * b
            symbol = 1 if x % 3 == 0 else -1
            assert jacobi(b, n) == 1
            assert jacobi(h, n) == 1
            assert jacobi(a + b, n) == symbol
            assert jacobi(a + b * (x - 1), n) == -symbol
            grid[s][q] = mpz(n)
            hit = powmod(257, (n - 1) // 2, n) == n - 1
            assert hit == bool(is_prime(n))
            if hit:
                good.append(n)
                affine(x, n, a, b)
    start = process_time()
    found, both = batch(grid)
    end = process_time()
    assert len(good) == expected and found == prod(good)
    assert both > 1
    for values in grid.values():
        for n in values.values():
            assert (powmod(257, (n - 1) // 2, n) == n - 1) == (n in good)
    print(
        "Columns, rows, hits, discarded bits, batch and individual CPU ms",
        len(columns),
        len(indices),
        len(good),
        both.bit_length(),
        (end - start) * 1000,
        (process_time() - end) * 1000,
    )


def full():
    ctx.prec = 96
    for s in range(6000, 12000):
        if s % 257 == 0:
            continue
        a, b = seed(s)
        h = a * a - a * b + b * b
        period = 8 * b * abs(a + b) * h
        # Each q is a unit and q^M is 1 at the needed prime factors.
        x = pow(A * s**6, D, period)
        n = x * x - x + 1
        sig = 1 if s % 3 == 0 else -1
        assert jacobi(b, n) == 1
        assert jacobi(a + b, n) == sig and jacobi(h, n) == 1
        u = a - b + b * x
        if u % 2 == 0:
            u //= 2
        assert u % 2 == 1 and jacobi(h, u) == -sig
    data = MASK.read_bytes()
    assert (
        sha256(data).hexdigest()
        == "b91904402307ce3e250b42dfc2973064056744caf1ce4cc540fa3f0274f7339f"
    )
    table = np.unpackbits(np.frombuffer(data, np.uint8), bitorder="little").reshape(
        len(ROWS), 6000
    )
    assert int(table.sum()) == 4734622
    assert table.any(axis=0).sum() == 5977 and table.any(axis=1).sum() == 1089
    lg2 = arb(2).log()

    def length(base, power):
        if base & (base - 1) == 0:
            return power * (base.bit_length() - 1) + 1
        return int((power * arb(base).log() / lg2).floor().unique_fmpz()) + 1

    s_bits = sum(length(s, M) for s in range(6000, 12000) if s % 257)
    q_bits = sum(length(q, M) for q in ROWS)
    c_bits = length(ODD, D)
    k = SHIFT * D
    total = s_bits + q_bits + c_bits + k - 1
    assert total == 158244325923
    print(
        "Column, row and fixed odd scalar bits, binary exponent, total",
        s_bits,
        q_bits,
        c_bits,
        k,
        total,
    )
    for count in [4734622, 3256872]:
        lower = count * 332242919
        print(
            "Candidates, scalar bit ratio bound, TB, device-years",
            count,
            count * 166121460 / total,
            lower / 8e12,
            lower * (k - 1) / 4 / 320e9 / 31557600,
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    full()
    check([581, 324, 20370, 624834], [57, 28, 50, 35], 4)
    check([1352, 5721, 122913, 624834], [41, 22, 36, 35], 4)
    check([581, 324, 20370, 624834], [1, 2, 3, 4], 0)
