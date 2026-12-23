"""Compute the four-square query by lifting one low residue at a time."""

from math import isqrt
from statistics import median
from time import process_time

import numpy as np
from flint import fmpz

from grid_sphere_aligned import marks
from grid_sphere_four import LIMIT, M, S, select
from proth_diffusion_fareyaggregate import direction, restrict
from proth_diffusion_pascalwheel import certificate
from proth_eta_strips import ceil_div, roots
from proth_eta_window import dilate, multiply, theta


def layout(m, limit):
    height = m + limit.bit_length()
    k = (height + 2) // 3
    radius = 1 << ((height + 1) // 2)
    width = radius >> (k + 2)
    assert m >= 2 * k + 3 and 8 * width**2 <= 1 << k
    return k, radius, width


def line_roots(z, j, w, q, target, k, m):
    """Residual congruence after restricting the lifts to one straight line."""
    base = 1 << k
    a = 2 * (w * w + q * q)
    b, rem = divmod((1 + 4 * z) * w + 4 * j * q, base)
    assert rem == 0
    c, rem = divmod(z + 2 * (z * z + j * j) - target, base**2)
    assert rem == 0
    bits = m - 3 - 2 * k
    mask = a | b | c
    common = min(bits, (mask & -mask).bit_length() - 1)
    if common == bits:
        yield 0, 1
    elif ((a | b) >> common) & 1:
        yield from roots(a >> common, b >> common, c >> common, bits - common)


def lift(b, m, limit):
    """Mark all high parts i with odd count of x²+16j²=b+2^m i, x,j>0."""
    k, radius, width = layout(m, limit)
    base = 1 << k
    assert 0 < b < 1 << m and b % (8 * base) == 1
    target = (b - 1) // 8
    flags = np.zeros(limit + 1, dtype=bool)
    lines = tests = 0
    for seed in range(base):
        j0 = seed * pow(1 + 4 * seed**2, -1, base) % base
        z0 = -2 * seed * j0 % base
        inv = pow(1 + 4 * z0, -1, base)
        slope = -4 * j0 * inv % base
        offset = (target - z0 - 2 * (z0 * z0 + j0 * j0)) // base * inv % base
        r, q, w = direction(slope, base, 2 * width)
        lo = ceil_div(-radius - 1 - 4 * z0, 4 * base)
        hi = (radius - 1 - 4 * z0) // (4 * base)
        first = int(j0 == 0)
        last = (radius // 4 - j0) // base
        line = ceil_div(q * (lo - offset) - max(w * first, w * last), base)
        if q * (hi - offset) - min(w * first, w * last) < line * base:
            continue
        v = first + (line * pow(r, -1, q) - first) % q
        u = (w * v + q * offset + line * base) // q
        left, right = restrict(0, (last - v) // q, u, w, lo, hi)
        if left > right:
            continue
        lines += 1
        z = z0 + base * (u + w * left)
        j = j0 + base * (v + q * left)
        for start, step in line_roots(z, j, w, q, target, k, m):
            for t in range(start, right - left + 1, step):
                tests += 1
                x = 1 + 4 * (z + base * w * t)
                y = 4 * (j + base * q * t)
                index, rem = divmod(x * x + y * y - b, 1 << m)
                assert rem == 0 and index >= 0
                if index <= limit and x % 3 and y % 3:
                    flags[index] ^= True
    return flags, lines, tests


def coordinates(limit):
    """Independent positive-pair table for W^5, including even indices."""
    ps = np.arange(1, isqrt(limit) + 1, dtype=np.int64)
    squares = ps[ps % 3 != 0] ** 2
    flags = np.zeros(limit + 1, dtype=bool)
    for y in 4 * squares:
        if y > limit:
            break
        indices = y + squares[: squares.searchsorted(limit - y, side="right")]
        flags[indices] ^= True
    return flags


def answers(lower, upper, z, count):
    for c in range(count):
        high = z + 72 * c * c
        yield bool(np.count_nonzero(lower[: high + 1] & upper[high::-1]) % 2)


def direct_power():
    m, z = 9, 17
    d = 1 << m
    b = 1 + (1 << 8)
    limit = (z + 72) * d + b
    w = theta(limit)[0]
    power = w
    for stride in (4, d, 4 * d):
        power = multiply(power, dilate(w, stride, limit), limit)
    high = coordinates(z + 72)
    for offset in range(1, b + 1, 8):
        low = coordinates(limit)[offset::d]
        bits = list(answers(low, high, z, 2))
        assert bits == [bool((power >> ((z + h) * d + offset)) & 1) for h in (0, 72)]
    print("Raw four-factor comparisons", 2 * len(range(1, b + 1, 8)))


def small():
    # Four selected phases cover the four possible sets of prime addresses.
    m, s, z = 19, 10, 17
    positions = np.array([5, 17])
    high = coordinates(z + 72)
    table = high[positions[:, None] + np.array([0, 72])]
    assert table.tolist() == [[True, False], [True, True]]
    for b, expected in [
        (295937, (5, 17)),
        (323585, ()),
        (446465, (5,)),
        (495617, (17,)),
    ]:
        k = (z << m) + b
        assert k % 3 == 0
        low = np.zeros(z + 73, dtype=bool)
        flags, _, _ = marks(b, 3 << m, 1 + (z + 72) // 3, m - 3)
        for i in range(z + 73):
            n = b + (i << m)
            if n % 3 == 2:
                low[i] = bool(flags[i // 3])
                assert low[i] == bool(
                    sum(
                        isqrt(n - 4 * j * j) ** 2 == n - 4 * j * j
                        for j in range(1, isqrt(n // 4) + 1)
                    )
                    % 2
                )
            if z - i in positions:
                assert (
                    certificate(n, s) == bool(fmpz(n).is_prime()) == (z - i in expected)
                )
        bits = list(answers(low, high, z, 2))
        assert bits == [len(expected) % 2, 17 in expected]
        result = select(
            positions, table, 1, lambda draw, col, bits=bits: bits[col], cap=2
        )
        assert result == ((0, expected[0]) if len(expected) == 1 else None)
    print("All four hit patterns passed the reduced two-address search")


def benchmark(m):
    z = 383
    limit = z + 72
    high = coordinates(limit)
    k, _, _ = layout(m, limit)
    s = k + 3
    b = 1 + (1 << (m - 1))
    while ((z << m) + b) % 3:
        b += 1 << s
    assert b % 24 == 17
    active = [int(r) for r in np.flatnonzero(high[: z + 1])]
    numbers = [b + ((z - r) << m) for r in active]

    def direct():
        return [certificate(n, s) for n in numbers]

    def read():
        low, lines, tests = lift(b, m, limit)
        return low, lines, tests, list(answers(low, high, z, 2))

    def timed(fn):
        samples = []
        for _ in range(3):
            start = process_time()
            result = fn()
            samples.append(1000 * (process_time() - start))
        return result, median(samples)

    (low, lines, tests, bits), ms = timed(read)
    primes, direct_ms = timed(direct)
    assert primes == [bool(fmpz(n).is_prime()) for n in numbers]
    start = process_time()
    other, _, _ = marks(b, 3 << m, 1 + limit // 3, m - 3)
    linear_ms = 1000 * (process_time() - start)
    assert np.array_equal(low[::3], [bool(other[i]) for i in range(len(low[::3]))])
    assert not low[1::3].any() and not low[2::3].any()
    assert all(low[z - r] for r, prime in zip(active, primes, strict=True) if prime)
    print(
        "m,k,lines,tests,answers,labels,primes,lift ms,linear ms,direct ms",
        m,
        k,
        lines,
        tests,
        bits,
        len(numbers),
        sum(primes),
        ms,
        linear_ms,
        direct_ms,
    )


if __name__ == "__main__":
    assert (M + LIMIT.bit_length() + 2) // 3 == 110_730_946 < S - 3
    direct_power()
    small()
    for exponent in (31, 35, 39, 43):
        benchmark(exponent)
