"""Project elliptic witnesses using short odd multiples of long signed blocks."""

from math import prod
from statistics import median
from time import process_time

import gmpy2 as g
from flint import fmpz

from grid_heritage_witness import certificate, proposal, seed_for, signed_block
from grid_inspector_union import ARCHIVE, A, K
from grid_reuse_construct import add_x, affine_mul, double_x


def adjacent(n, u, x):
    """Return the affine abscissas of [u]R and [u+1]R for x(R)=x."""
    a = (x, 1)
    b = double_x(a, n)
    for bit in bin(u)[3:]:
        c = add_x(a, b, x, n)
        if bit == "0":
            a, b = double_x(a, n), c
        else:
            a, b = c, double_x(b, n)
    inv = pow(a[1] * b[1], -1, n)
    return a[0] * b[1] * inv % n, b[0] * a[1] * inv % n


def block(n, a, k, u, sign):
    """Apply [u 2^k + sign] on a twist normalized at (a,1)."""
    point = signed_block(n, k, a)
    if point is None:
        raise ValueError("doubling left the affine chart")
    x, y = point
    d = (a**3 - a) % n
    if u > 1:
        z, next_x = adjacent(n, u, x)
        numerator = z**3 - z + x**3 - x - (next_x + z + x) * (z - x) ** 2
        y = numerator * pow(2 * d * y, -1, n) % n
        x = z
    slope = (y - sign) * pow(x - a, -1, n) % n
    return (d * slope**2 - x - a) % n


def multiplier(blocks):
    return prod((u << k) + sign for k, u, sign in blocks)


def project(n, blocks):
    v = multiplier(blocks)
    current = (seed_for(v), 1)
    for _ in range(6):
        current = double_x(current, n)
    try:
        x = current[0] * pow(current[1], -1, n) % n
        for k, u, sign in blocks * 2:
            x = block(n, x, k, u, sign)
        return x, 1
    except (ValueError, ZeroDivisionError):
        return None


def costs():
    factors = [(p, 1, -1) for p in ARCHIVE[1:]]
    variables = [(K + 2 * i, 17 * a, 1) for i, a in enumerate(A)]
    for blocks in (factors, factors + variables):
        v = multiplier(blocks)
        assert 4 * (8 * v) ** 2 < (1 << ARCHIVE[0]) - 1
        assert all((u << k) + 1 < (1 << ARCHIVE[0]) - 1 for k, u, _ in blocks)
        dense = 28 + 10 * ((v * v).bit_length() - 1)
        short = 24 + 2 * sum(
            6 * k + (4 + 10 * (u.bit_length() - 1) if u > 1 else 0)
            for k, u, _ in blocks
        )
        print(
            "blocks, dense, short, reduction",
            2 * len(blocks),
            dense,
            short,
            1 - short / dense,
        )


def controls():
    for s, p, k, a in ((521, 107, 107, 775), (607, 89, 181, 51)):
        blocks = [(p, 1, -1), (k, 17 * a, 1)]
        v = multiplier(blocks)
        P = (1 << s) - 1
        n = 1 + (8 * g.mpz(v) * P) ** 4
        assert fmpz(P).is_prime() and P**8 > n and 4 * (8 * v) ** 2 < P
        assert pow(g.mpz(3), n - 1, n) == 1
        assert g.gcd(pow(g.mpz(3), (n - 1) // P, n) - 1, n) == 1
        seed = seed_for(v)
        expected = affine_mul((seed, 1), (8 * v) ** 2, seed**3 - seed, n)
        fast = project(n, blocks)
        assert expected[0] == fast[0] and certificate(n, s, fast) == 2
        dense_times = []
        block_times = []
        for step in range(6):
            for plain in (step % 2 == 0, step % 2 == 1):
                start = process_time()
                if plain:
                    x, z = proposal(n, 3, v)
                    dense_times.append(process_time() - start)
                else:
                    x, z = project(n, blocks)
                    block_times.append(process_time() - start)
                assert z and (x - z * fast[0]) % n == 0
        print(
            "bits, ladder, signed, speedup",
            n.bit_length(),
            median(dense_times),
            median(block_times),
            median(dense_times) / median(block_times),
        )


if __name__ == "__main__":
    costs()
    controls()
