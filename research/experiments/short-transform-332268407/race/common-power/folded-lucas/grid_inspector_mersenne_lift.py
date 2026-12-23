"""Whole binary-section checks for finite approximations to the inverse series."""

import resource
from math import isqrt
from time import process_time

import numpy as np
from flint import ctx, nmod_poly

from grid_inspector_mersenne_bins import compose_binary, inverse_table
from grid_inspector_mersenne_cubic import indices


def inverse_sections():
    size = 1 << 17
    b = inverse_table(size)
    q = b.pow_trunc(8, size - 1).left_shift(1)
    seed = [0] * size
    for i in indices(size - 1, 2):
        seed[i + 1] = 1
    sparse = nmod_poly(seed, 2)
    main = b.mul_low(sparse, size)
    checked = 0
    for m in (1, 2, 4, 8):
        step = 4 ** (m - 1)
        root = isqrt(8 * size - 1)
        for r in range(1, 4 * m, 4):
            first = -root + (root + r) % (4 * m)
            powers = sorted((i * i - 1) // 8 for i in range(first, root + 1, 4 * m))
            partial = main.mul_low(compose_binary(powers, q, size), size)
            assert all(partial[i * step] == sparse[i] for i in range(size // step))
            checked += size // step
    print("Inverse progression coefficients", checked)


def base_triples(limit):
    """Generate the initial sphere for all multipliers 1..limit."""
    bound = isqrt(16 * limit)
    out = []
    for x in range(-bound + (2 + bound) % 8, bound + 1, 8):
        for y in range(-bound + (1 + bound) % 4, bound + 1, 4):
            for z in range(-bound + (1 + bound) % 4, bound + 1, 4):
                norm = x * x + y * y + 3 * z * z
                if norm % 16 or norm > 16 * limit:
                    continue
                out.append(((x - 2) // 8, (y - 1) // 4, (z - 1) // 4, norm // 16))
    return out


def predicted_mask(limit):
    mask = 0
    for x in range(1, isqrt(limit) + 1, 2):
        if x % 3:
            for y in range(isqrt((limit - x * x) // 2) + 1):
                if y == 0 or y % 3:
                    mask ^= 1 << (x * x + 2 * y * y - 1)
    return mask


def packed_spheres(m, triples, threshold_mask):
    # At depth k0 the norm is zero mod 8m for every h.
    k0 = 2
    current = triples
    while 1 << (2 * k0 - 3) < m:
        current = [
            (
                b,
                3 * c + 2 * a + 1 if sign == 1 else 3 * c - 2 * a,
                -c + 2 * a if sign == 1 else -c - 1 - 2 * a,
                h,
            )
            for a, b, c, h in current
            for sign in (1, -1)
        ]
        k0 += 1
    modes = np.arange(m, dtype=np.int64)
    f = (modes + 2 * modes**2) % m
    inverse = np.empty_like(modes)
    inverse[(3 * f) % m] = modes
    a, b = np.indices((m, m), dtype=np.int64).reshape(2, -1)
    c = inverse[(-1 - 4 * f[a] - f[b]) % m]
    values = np.zeros(m * m, np.uint64)
    for u, v, w, h in current:
        i = (u % m) * m + v % m
        assert c[i] == w % m
        values[i] ^= np.uint64(1 << (h - 1))
    plus = b * m + (3 * c + 2 * a + 1) % m
    minus = b * m + (3 * c - 2 * a) % m
    left = (2 * a - b) % m
    right = (-1 - 2 * a - b) % m
    output = {}
    for k in range(k0, m + 3):
        if k >= m // 2:
            row = np.zeros(m, np.uint64)
            np.bitwise_xor.at(row, left, values)
            np.bitwise_xor.at(row, right, values)
            output[k] = row
        child = np.zeros_like(values)
        np.bitwise_xor.at(child, plus, values)
        np.bitwise_xor.at(child, minus, values)
        values = child
    assert np.all(output[m] == threshold_mask)
    assert not output[m + 1].any() and not output[m + 2].any()
    return output


def check_shrinking():
    limit = 64
    triples = base_triples(limit)
    mask = predicted_mask(limit)
    squares = sum(
        1 << (h - 1)
        for t in (1, 3)
        for r in range(1, isqrt(limit // t) + 1, 2)
        if (h := t * r * r) <= limit
    )
    assert mask == squares
    print("Base triples, 64-multiplier mask", len(triples), hex(mask))
    tables = {m: packed_spheres(m, triples, mask) for m in (8, 16, 32, 64, 128)}
    compared = 0
    for m, rows in tables.items():
        for small, reduced in tables.items():
            if small >= m:
                continue
            for d in range((small - 4) // 3 + 1):
                expected = np.tile(reduced[small - d], m // small)
                assert (rows[m - d] == expected).all()
                compared += m * limit
    print("All-class reductions compared", compared)


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (6, 7))
    ctx.threads = 1
    start = process_time()
    inverse_sections()
    check_shrinking()
    print("CPU seconds", process_time() - start)
