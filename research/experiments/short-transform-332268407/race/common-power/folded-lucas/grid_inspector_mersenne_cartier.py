"""Check the shared theta tower and the full and unary Cartier filters."""

import resource
from math import isqrt

from flint import ctx, nmod_mpoly_ctx, nmod_poly

from grid_inspector_mersenne_bins import compose_binary, inverse_table


def check_intertwiner():
    """Cross-multiply the two rational maps over F2[x,v]."""
    x, v = nmod_mpoly_ctx.get(["x", "v"], 2).gens()
    source = v**3 * (v + 1)
    target = v * (v + 1) ** 3

    def double(a, b, param):
        return a**4 + param * b**4, (a * b) ** 2

    def transfer(a, b):
        base = (a + v * b) ** 2
        return a * (base + v * b**2), b * base

    left, left_den = transfer(*double(x, 1, source))
    right, right_den = double(*transfer(x, 1), target)
    assert left_den and right_den and left * right_den == right * left_den


def check_orbits(m):
    """Distinguish every theta product by order and a short normalized prefix."""
    mask = (1 << (4 * m + 1)) - 1
    signatures = set()
    for r in range(1, 2 * m, 2):
        a = 2 * m - r
        b = 2 * m + r
        unit = 1 + (1 << a) + (1 << b)
        fifth = (unit ^ (unit << (4 * a)) ^ (unit << (4 * b))) & mask
        for s in range(1, 2 * m, 2):
            prod = (
                fifth ^ (fifth << (3 * (2 * m - s))) ^ (fifth << (3 * (2 * m + s)))
            ) & mask
            signatures.add((5 * r * r + 3 * s * s, prod))
    assert len(signatures) == m * m
    return len(signatures)


def binary_series(indices, size):
    data = [0] * size
    for i in indices:
        data[i] ^= 1
    return nmod_poly(data, 2)


def norm_sections(m, size):
    """Direct q-side counts with z positive for the full filter."""
    unary = [0] * size
    full = [0] * size
    bound = 8 * m * size - 1
    for u in range(1, isqrt((bound - 5) // 3) + 1, 2):
        partial = 5 + 3 * u * u
        if partial % (8 * m) == 0:
            unary[partial // (8 * m)] ^= 1
        for z in range(1, isqrt((bound - partial) // 32) + 1):
            n = partial + 32 * z * z
            if n % (8 * m) == 0:
                full[n // (8 * m)] ^= 1
    return nmod_poly(unary, 2), nmod_poly(full, 2)


def check_filters(m):
    size = 2 * m + 12
    length = m * size
    delta = binary_series((u * u for u in range(1, isqrt(size - 1) + 1, 2)), size)
    b = inverse_table(length)
    q = b.pow_trunc(8, length - 1).left_shift(1)
    shifts = [4**i for i in range(length.bit_length()) if 4**i < 3 * length]
    u = binary_series(((n - 1) // 3 for n in shifts), length)
    w4 = binary_series((n for n in shifts if 4 <= n < length), length)
    bound = isqrt(8 * length - 1) // (4 * m) + 1
    exps = sorted(
        2 * m * k * k + k for k in range(-bound, bound + 1) if 2 * m * k * k + k < size
    )
    branch = b.mul_low(compose_binary([m * a for a in exps], q, length), length)
    root = binary_series(exps, size).pow_trunc(5, size)
    direct = norm_sections(m, size)
    for exact, unit in ((True, b), (False, branch)):
        unary = unit.pow_trunc(5, length).mul_low(u, length - 1).left_shift(1)
        for series, norm in zip(
            (unary, unary.mul_low(w4, length)), direct, strict=True
        ):
            support = [i for i in range(size) if int(series[m * i])]
            actual = compose_binary(support, delta, size)
            expected = norm if exact else norm.mul_low(root, size)
            assert actual == expected, (m, exact)
            assert actual.truncate(2 * m) == norm.truncate(2 * m)
    return size * 4


def sibling_witness(m, a):
    """Scale the unique norm 35 to hit the lower of two sibling classes."""
    if a < m:
        return a, 1
    gap = 2 * m - a
    c = 1
    while c * gap < m:
        c *= 3
    if c >= 27:
        if 4 * c * gap < 5 * m:
            c = 13 * (c // 9)
        elif 4 * c * gap > 11 * m:
            c = 13 * (c // 27)
    return abs(2 * m - c * gap), c


def check_siblings():
    a = 1
    checked = 0
    scales = set()
    for h in range(1, 4097):
        m = 1 << h
        (a,) = (r for r in (a, 2 * m - a) if (5 * r * r + 35) % (8 * m) == 0)
        if m < 256:
            continue
        r, c = sibling_witness(m, a)
        assert 0 < r < m and c % 2
        multiple = 5 * r * r + 35 * c * c
        assert multiple % (8 * m) == 0
        assert multiple < 5 * (2 * m - r) ** 2
        assert 35 * c * c < 8 * m * (2 * m - r)
        if c not in scales:
            scales.add(c)
            norm = 35 * c * c
            solutions = []
            for z in range(1, isqrt(norm // 32) + 1):
                u = isqrt((norm - 32 * z * z) // 3)
                if u > 0 and 3 * u * u + 32 * z * z == norm:
                    solutions.append((u, z))
            assert solutions == [(c, c)]
        checked += 1
    return checked, sorted(scales)


def main():
    resource.setrlimit(resource.RLIMIT_CPU, (5, 6))
    ctx.threads = 1
    check_intertwiner()
    print("sibling checks and scales", check_siblings())
    signatures = entries = 0
    for h in range(1, 9):
        m = 1 << h
        signatures += check_orbits(m)
        entries += check_filters(m)
    print("distinct pair checks", signatures, "series coefficients", entries)


if __name__ == "__main__":
    main()
