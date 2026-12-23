"""Check whether several congruence tables can certify the highlighted Pell rows."""

from hashlib import sha256
from math import prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_affine_point_rate import crt
from grid_parallel_pellrows import (
    COLUMNS,
    HEIGHT,
    ORDER,
    ROWS,
    SPLIT,
    direct,
    fixed_parameters,
    lookup,
    packed_read,
    product,
    projected_length,
    sieve_bound,
    small_primes,
    wheel,
)

OBSERVED_BITS = 29_900_000
MASK = "430efd72fa87cd34d5788134c692492099441532fc991292837c97ab908053fc"


def small_check():
    """Two rows with identical projections, with actual primes in just the first."""
    y, d, modulus = 235921, 16, 768
    assert y % 4 == 1 and (67941 - 6501) % (8 * 5 * modulus) == 0
    nx = projected_length(18, 8, 2)
    ny = projected_length(16, 4, 2)
    xs = np.arange(1, 2 * nx, 2) ** 2
    ys = d * np.arange(1, 2 * ny, 2) ** 2
    bins = np.bincount(((xs[:, None] + ys) % modulus).ravel(), minlength=modulus)
    # Retain every odd coordinate for a separate cyclic convolution.
    full_x = np.bincount(np.arange(1, 2**19, 2) ** 2 % modulus, minlength=modulus)
    full_y = np.bincount(d * np.arange(1, 2**17, 2) ** 2 % modulus, minlength=modulus)
    counts = np.convolve(full_x, full_y)
    folded = counts[:modulus].copy()
    folded[:-1] += counts[modulus:]
    assert folded.sum() == 2**34 and np.array_equal(folded % 2, bins % 2)
    for z, expected in [(6501, [1, 0, 0, 1]), (67941, [0] * 4)]:
        labels = [2 * y**2 - (z + 40 * j) ** 2 for j in range(4)]
        assert all(2**36 < n < 2**37 and n % 5 == 1 and n % 16 == 9 for n in labels)
        primes = [int(fmpz(n).is_prime()) for n in labels]
        assert primes == [direct(n, d) for n in labels] == expected
        short = [int(bins[n % modulus] % 2) for n in labels]
        assert short == [1, 0, 0, 1]
        print("Small row, primes, projected marks", z, primes, short)


def prime_pool():
    """Segmented sieve of 7 mod 8 primes, retaining a short prefix for the fixed grid."""
    divisors = list(small_primes(2**15))[1:]
    count = 0
    for start in range(SPLIT, 2**30, SPLIT):
        available = bytearray([1]) * (SPLIT // 8)
        for p in divisors:
            if p * p >= start + SPLIT:
                break
            first = (-(start + 7) * pow(8, -1, p)) % p
            available[first::p] = bytes((len(available) - first + p - 1) // p)
        count += available.count(1)
        if start == SPLIT:
            indices = np.flatnonzero(np.frombuffer(available, dtype=np.uint8))
            prefix = (start + 7 + 8 * indices[: COLUMNS + 64]).tolist()
    assert count == 13_083_890
    assert count - (HEIGHT + 1 + OBSERVED_BITS) // 25 >= COLUMNS
    print(
        "Pool, guaranteed available per fresh row",
        count,
        count - (HEIGHT + 1 + OBSERVED_BITS) // 25,
    )
    return prefix


def fresh_bound(density):
    public_bits = 3 + 216697 * 512 + 24954690
    length_bits = HEIGHT - 100 - public_bits - OBSERVED_BITS - 1
    period_bits = public_bits + OBSERVED_BITS + 60 * COLUMNS
    assert period_bits < HEIGHT - 101
    risk = sieve_bound(density, length_bits, OBSERVED_BITS)
    short_rows = arb(2) ** -80
    assert 14 * risk + short_rows < arb("0.00558")
    assert 1254 * risk + short_rows < arb("0.5")
    print("CRT period bit bound, 14-guess probability ceiling", period_bits, 14 * risk + short_rows)


def choose_columns(prefix, step, y0, period):
    """Avoid primes dividing any Y_i or the prescribed period."""
    modulus = product(prefix)
    start, delta, excluded = y0 % modulus, 2 * step % modulus, period % modulus
    chosen = []
    for p in prefix:
        assert p % 8 == 7 and fmpz(p).is_prime() and delta % p
        first_zero = (-int(start % p) * pow(int(delta % p), -1, p)) % p
        if excluded % p and first_zero >= ROWS:
            chosen.append(p)
        if len(chosen) == COLUMNS:
            break
    assert len(set(chosen)) == COLUMNS
    return chosen


def column_conditions(primes, column_stride):
    """Combine z_start(i) = u_j Y_i + p_j - j * column_stride modulo p_j²."""
    modulus = product(primes) ** 2
    stride = column_stride % modulus
    nodes = []
    for j, p in enumerate(primes):
        square = p**2
        root = pow(2, (p * (p - 1) + 2) // 4, square)
        assert root**2 % square == 2
        nodes.append((fmpz(square), fmpz(root), (p - j * (stride % square)) % square))
    while len(nodes) > 1:
        nodes = [
            (m * n, crt(u, m, v, n), crt(a, m, b, n))
            for (m, u, a), (n, v, b) in zip(nodes[::2], nodes[1::2], strict=True)
        ]
    assert nodes[0][0] == modulus
    return nodes[0]


def verify_columns(primes, modulus, step, y0, start, slope, column_stride):
    """Independently expand the new labels as quadratics in the row number."""
    y, dy, z, dz, stride = (
        value % modulus for value in (y0, 2 * step, start, slope, column_stride)
    )
    rows = np.arange(ROWS, dtype=np.int64)
    for j, p in enumerate(primes):
        square = p**2
        a, b, c, e, s = (int(v % square) for v in (y, dy, z, dz, stride))
        c = (c + j * s) % square
        constant = (2 * a * a - c * c) % square
        linear = (4 * a * b - 2 * c * e) % square
        assert (2 * b * b - e * e) % square == 0
        assert constant % p == linear % p == 0
        assert np.all((constant // p + rows * (linear // p)) % p)
    print("All positions with a divisor of exponent one", len(primes) * ROWS)


def projected_masks(step, y0, start, slope, column_stride):
    """Evaluate the new grid modulo the full 44-bit period by first differences."""
    modulus = ORDER << 21
    other = ORDER + 2
    assert modulus * other == (2**46 - 1) << 21
    assert y0 % ORDER == 1 and start % ORDER == 1
    assert step % ORDER == slope % ORDER == column_stride % ORDER == 0
    tables = {d: lookup(d) for d in (8, 16)}
    reads = np.zeros((ROWS, COLUMNS), dtype=np.uint8)
    indices = np.arange(COLUMNS, dtype=np.int64)

    def coefficients(m):
        return [int(v % m) for v in (y0, 2 * step, start, slope, column_stride)]

    y, dy, z, dz, s = coefficients(modulus)
    second = -2 * s**2 % modulus
    big_y, big_dy, big_z, big_dz, big_s = coefficients(other)
    for i in range(ROWS):
        a, b = (y + i * dy) % modulus, (z + i * dz) % modulus
        # Each increment is below 2^44, so even 4096 partial sums fit in int64.
        first = -(2 * b * s + s**2) % modulus
        differences = np.empty(COLUMNS, dtype=np.int64)
        differences[0] = (2 * a**2 - b**2) % modulus
        differences[1:] = (first + second * indices[:-1]) % modulus
        values = differences.cumsum() % modulus
        assert np.all(values % ORDER == 1) and np.all(values % 16 == 9)
        small = values < 2**41
        d = 16 if a % 4 == 1 else 8
        reads[i, small] = tables[d][(values[small] - 1) // ORDER] % 2
        # A short pair must add to exactly this 44-bit residue. For 67 bits
        # that value must also equal the label modulo 2^23 + 1.
        yy = (big_y + i * big_dy) % other
        zz = (big_z + i * big_dz + big_s * indices[small]) % other
        assert np.all((2 * yy**2 - zz**2 - values[small]) % other)
    digest = sha256(np.packbits(reads, bitorder="little")).hexdigest()
    assert digest == MASK and int(reads.sum()) == 71844
    assert packed_read(reads) == (8195346, 1053181)
    print("Composite copy, 44-bit and 67-bit highlights", int(reads.sum()), 0, digest)


def fixed_copy(parameters, prefix):
    step, y0, z0, k, radius = parameters
    column_stride = 8 * step * k
    odd = fmpz(prod(2**h - 1 for h in range(1, 1001)))
    shift = OBSERVED_BITS - odd.bit_length()
    assert shift >= 400000
    period = odd << shift
    assert period.bit_length() == OBSERVED_BITS
    primes = choose_columns(prefix, step, y0, period)
    modulus, root, offset = column_conditions(primes, column_stride)
    spacing = (8 * step * odd) << shift
    inverse = pow(spacing % modulus, -1, modulus)
    change_start = ((root * (y0 % modulus) + offset - z0 % modulus) * inverse) % modulus
    change_slope = ((root * (2 * step % modulus) - 8 * step % modulus) * inverse) % modulus
    start = z0 + spacing * change_start
    slope = 8 * step + spacing * change_slope
    assert (start - z0) % spacing == (slope - 8 * step) % spacing == 0
    assert 89 * radius < 100 * y0 < 100 * (y0 + 2 * step * (ROWS - 1)) < 91 * radius
    last = start + slope * (ROWS - 1) + column_stride * (COLUMNS - 1)
    assert 0 < start < last and 100 * last < 51 * radius
    print(
        "Observed modulus bits, prime range, CRT bits",
        period.bit_length(),
        primes[0],
        primes[-1],
        modulus.bit_length(),
    )
    verify_columns(primes, modulus, step, y0, start, slope, column_stride)
    projected_masks(step, y0, start, slope, column_stride)
    return start, slope


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.prec = 130
    ctx.threads = 1
    started = process_time()
    small_check()
    candidates = prime_pool()
    wheel_modulus, density = wheel()
    fresh_bound(density)
    fixed_copy(fixed_parameters(wheel_modulus), candidates)
    print("CPU seconds", round(process_time() - started, 3))
