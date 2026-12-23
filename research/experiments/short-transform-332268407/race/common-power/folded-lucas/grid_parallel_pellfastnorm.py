"""Finite complementary extraction and the balanced split of the triangular input."""

from fractions import Fraction
from math import gcd, pi
from time import process_time

import numpy as np
from flint import arb, arb_poly, ctx, fmpz

from grid_parallel_pellnormread import WIDTH, M, certified, lift, triangle

EXPONENT = 56


def harmonic_check(m, a):
    n = a << (m - 2)
    h = 1 << ((n.bit_length() - 1) // 2)
    assert n == 2 * h * h
    data = np.array([int(x) for x in triangle(n).coeffs()], dtype=float) / (2 * n)
    matrix = data.reshape(2 * h, h).T
    angles = (1 - matrix) * (pi / 2)
    first = np.cos(angles)
    assert np.max(np.abs(first @ first.T - h * np.eye(h))) < 1e-9
    singular = np.linalg.svd(matrix, compute_uv=False) / np.sqrt(h)
    assert 16 / pi**2 - 1 < singular[-1] <= singular[0] <= 1
    # Measured rank needed to halve the Frobenius norm of the tail after harmonic eight.
    rest = matrix - sum(8 / (pi * k) ** 2 * np.cos(k * angles) for k in (1, 3, 5, 7))
    tail = np.linalg.svd(rest, compute_uv=False)
    energy = np.cumsum(tail**2)
    need = int(np.searchsorted(energy, 0.75 * energy[-1])) + 1
    print(
        "m, rows, min/max normalized singular values, tail rank",
        m,
        h,
        singular[-1],
        singular[0],
        need,
    )


def finite_norm(m, a, cutoff):
    """Group n^{-56} by the signed power-of-three basis, then take the relative norm."""
    n = a << (m - 2)
    f = 8 * n
    assert 1 < cutoff < f // 4
    power = 1
    data = []
    count = 0
    for _ in range(n):
        value = min(power, f - power)
        sign = 1
        if value > f // 4:
            value = f // 2 - value
            sign = -1
        if value <= cutoff and value % 3:
            data.append(arb(sign) / value**EXPONENT)
            count += 1
        else:
            data.append(0)
        power = (3 * power) % f
    assert count == sum(gcd(i, 6) == 1 for i in range(1, cutoff + 1))
    poly = arb_poly(data)
    while n > a:
        values = poly.coeffs()
        n //= 2
        even, odd = arb_poly(values[::2]), arb_poly(values[1::2])
        full = even * even - (odd * odd).left_shift(1)
        poly = full.truncate(n) - full.right_shift(n)
    return poly


def tail_bounds(m, a, b):
    """Enclose geometric tails without constructing the target Q."""
    assert m % 2 and a % 3 == 1 and (a & (a - 1)) == 0 and (b & (b - 1)) == 0
    k_bits = m + a.bit_length() - b.bit_length() - 2
    assert k_bits > 0 and k_bits >= b.bit_length()
    near = 2 * b * Fraction(3, 5) ** 55 * (1 + Fraction(5, 108))
    far_bits = 1 + 56 * (b.bit_length() - 1) - 52 * (k_bits + 1)
    nonlinear_bits = 2 + 56 * (a.bit_length() - 1) - 51 * m
    assert near < Fraction(1, 40) and far_bits < -20 and nonlinear_bits < -8
    print(
        "m, log2(K/3), near error, far and nonlinear log2 bounds",
        m,
        k_bits,
        float(near),
        far_bits,
        nonlinear_bits,
    )
    return k_bits


def rank_bounds():
    """Check the split sizes and the supply and diagonal-dominance inequalities."""
    h_bits = (M + WIDTH.bit_length() - 3) // 2
    assert M + WIDTH.bit_length() - 3 == 2 * h_bits + 1
    assert h_bits == 166_096_416
    print("Residual rank at least 3 times 2 to the power", h_bits - 80 - 8)
    y_bits = 164_000_000
    matching = 80_000_000
    assert y_bits < h_bits and 2 * h_bits > M
    assert y_bits - 2 - y_bits.bit_length() > matching + 1 + h_bits // 2
    assert matching + 4 < EXPONENT * (M - 2 * y_bits)
    print("Finite input rank at least 2 to the power", matching // 2)


def reduced(m, a, b):
    k_bits = tail_bounds(m, a, b)
    cutoff = 3 << k_bits
    ctx.prec = EXPONENT * (m + a.bit_length()) + 80
    t = lift(m, a)
    poly = finite_norm(m, a, cutoff)
    q = 1 << m
    counts = [0, 0]
    max_error = 0
    for r in range(2, 3 * a // 4 + 1, 3):
        label = 1 + r * q
        if any(label % p == 0 for p in range(2, b + 1)):
            continue
        assert label < cutoff * b and label < cutoff**2
        pos = t * r % (2 * a)
        value = poly[pos % a] * (1 if pos < a else -1) * label**EXPONENT / (q // 4)
        value += int(label > cutoff)
        prime = bool(fmpz(label).is_prime())
        assert certified(q, r) == prime
        error = abs(value - int(prime))
        assert error < arb(1) / 32
        max_error = max(max_error, float(error.upper()))
        counts[int(prime)] += 1
    print("m, composites, primes, maximal error", m, *counts, max_error)
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    totals = [0, 0]
    for e, width, screen in ((7, 64, 16), (9, 64, 32), (11, 64, 32), (9, 256, 32), (13, 16, 32)):
        harmonic_check(e, width)
        counts = reduced(e, width, screen)
        totals = [i + j for i, j in zip(totals, counts, strict=True)]
    print("Total composites and primes", *totals)
    assert totals == [23, 33]
    tail_bounds(M, WIDTH, 2**34)
    rank_bounds()
    print("CPU seconds", process_time() - start)
