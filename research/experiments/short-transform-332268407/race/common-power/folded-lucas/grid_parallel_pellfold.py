"""Test the combined periodic square counts, including periods longer than the labels."""

from ctypes import CDLL, POINTER, c_char_p, c_int, c_size_t, c_uint, c_uint64
from math import gcd, isqrt, prod
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_parallel_pellcheck import fixed_copy, prime_pool
from grid_parallel_pellrows import (
    COLUMNS,
    HEIGHT,
    ROWS,
    fixed_parameters,
    sieve_bound,
    wheel,
)

PREFIX_BITS = 45
MIN_H = 128
WORD = 2**64


def divisors(n):
    return sorted({d for k in range(1, isqrt(n) + 1) if n % k == 0 for d in (k, n // k)})


def periods():
    """Cover 2^h ± 1 by smaller divisors of the same types."""
    shifts = range(5, PREFIX_BITS + 1)
    heights = {a: divisors(HEIGHT - a) for a in shifts}
    large = {h for group in heights.values() for h in group if h >= MIN_H}
    queries = 2 * sum(a - 4 for a in shifts for h in heights[a] if h >= MIN_H)
    checks = set()
    for h in large:
        ds = [d for d in divisors(h) if d >= MIN_H]
        # The plus sign requires an odd quotient. The minus sign can also use
        # a plus divisor when the quotient is even.
        plus = next(d for d in ds if (h // d) % 2)
        checks.add((plus, 1))
        checks.add((ds[0], -1 if (h // ds[0]) % 2 else 1))
    # A subfamily already has a very large least common multiple.
    sizes = [2 * (HEIGHT - a) for a in shifts]
    lcm_floor = sum(n - 1 for n in sizes) - sum(
        gcd(n, m) for i, n in enumerate(sizes) for m in sizes[:i]
    )
    small = set(range(1, PREFIX_BITS + 1))
    small.update(h for group in heights.values() for h in group if h <= 2048)
    bits = 47 + sum(2 * h for h in small)
    print(
        "Large h, periods, reduced checks, log2 LCM lower",
        len(large),
        queries,
        len(checks),
        lcm_floor,
    )
    assert (len(large), queries, len(checks)) == (698, 23300, 273)
    return sorted(checks), bits


def fresh(density, bits):
    """Bound all large odd parts together, then expose the small dyadic periods."""
    two = arb(2)
    log2 = two.log()
    primes = np.ones(2**24, dtype=bool)
    for p in range(2, 2**12):
        if primes[p]:
            primes[p * p :: p] = False
    primes[2] = False  # Only odd divisors of R ± s enter the product.
    assert int(primes[2:].sum()) == 1_077_870

    def cost(j):
        return -2 * (1 - two ** (-arb(3) * j / 4)).log() / log2

    bands = sum(int(primes[2**j : 2 ** (j + 1)].sum()) * cost(j) for j in range(1, 24))
    tail = arb(HEIGHT + 1) / 24 * cost(24)
    assert bands + tail < 162
    # Two signs, 2^40 possible lengths, 2^89 targets, <2^23 positions,
    # a factor of two in the local estimate and 2^(-2048/4) from Rankin.
    moderate = two ** (1 + 40 + 89 + 23 + 1 - 512 + bands + tail)
    giant = two ** (1 + 40 + 89 + 23) * 34 * 64 * (two**-5000000 + two**-30000000)
    assert moderate + giant < two**-196
    print("Log2 product bounds, probability of any large hit", bands, tail, moderate + giant)
    length_bits = HEIGHT - 100 - (216697 * 512 + 24954690 + 3) - bits - 1
    individual = sieve_bound(density, length_bits, bits)
    risk = 14 * individual + two**-80 + moderate + giant
    print("Small period bits, 14-guess probability ceiling", bits, risk)
    assert risk < arb("0.000052")


def compile_scan(tmp):
    source = Path(__file__).with_suffix(".cpp")
    output = Path(tmp) / "fold.so"
    run(
        [
            "clang++",
            "-std=c++17",
            "-O3",
            "-Wall",
            "-Wextra",
            "-Werror",
            "-shared",
            "-fPIC",
            str(source),
            "-o",
            str(output),
        ],
        check=True,
    )
    scan = CDLL(str(output))
    scan.fraction.argtypes = [c_char_p, c_size_t, c_uint, c_int]
    scan.fraction.restype = c_uint64
    scan.closest.argtypes = [POINTER(c_uint64), c_uint, c_uint]
    scan.closest.restype = c_uint64
    return scan


def fractions(scan, number, checks):
    """Round one polynomial coefficient for every modulus with <2 units error."""
    length = (number.bit_length() + 7) // 8
    assert length * 8 < 2**29
    data = int(abs(number)).to_bytes(length + 16, "little")
    direction = -1 if number < 0 else 1
    return [(direction * scan.fraction(data, length, h, sign)) % WORD for h, sign in checks]


def cyclic_mask(period, d, shorten):
    """Compute the reduced-size cyclic convolution with full or shortened lists."""
    height = 12

    def histogram(count, scale):
        if shorten:
            length = period // (4 * scale)
            count = min(count % length, -count % length)
        coords = np.arange(1, 2 * count, 2, dtype=np.int64)
        return np.bincount((scale * coords**2) % period, minlength=period)

    xs = histogram(2**height, 1)
    ys = histogram(2 ** (height - 2), d)
    counts = np.convolve(xs, ys)
    counts[: period - 1] += counts[period:]
    return counts[:period] % 2


def small_checks(scan):
    """Check both signs and folded suffixes, including positive and empty bins."""
    total = 0
    for h in (2, 3, 4, 5):
        for sign in (-1, 1):
            period = 2**7 * (2**h + sign)
            for d in (8, 16):
                full = cyclic_mask(period, d, False)
                assert np.array_equal(full, cyclic_mask(period, d, True))
                total += int(full.sum())
    assert total > 0

    rng = Random(294317)
    checks = [(h, s) for h in (128, 129, 133, 2050, 4447, 5000) for s in (-1, 1)]
    for forced in (False, True):
        numbers = [(-1) ** j * rng.getrandbits(4500) for j in range(6)]
        if forced:
            numbers[0] = 0
        short = [fractions(scan, value, checks) for value in numbers]
        for (h, sign), coeff in zip(checks, zip(*short), strict=True):
            modulus = 2**h + sign
            for num, approx in zip(numbers, coeff, strict=True):
                delta = (approx * modulus - num * WORD) % (modulus * WORD)
                assert min(delta, modulus * WORD - delta) < 2 * modulus
            estimated = scan.closest((c_uint64 * 6)(*coeff), 12, 17)
            exact = modulus
            for i in range(12):
                for j in range(17):
                    n = sum(
                        a * b for a, b in zip(numbers, (1, i, j, i * i, i * j, j * j), strict=True)
                    )
                    exact = min(exact, n % modulus, -n % modulus)
            assert abs(estimated * modulus - exact * WORD) < 1400 * modulus
            assert (exact == 0) == forced
            # A modulus 500 bits above the input rounds even nonzero fractions to zero.
            assert (estimated == 0) == (forced or h == 5000)
    print("Small cyclic ones and independently checked scans", total, 2 * len(checks))


def coefficients(step, y0, start, slope, stride):
    yield 2 * y0**2 - start**2
    yield 8 * y0 * step - 2 * start * slope
    yield -2 * start * stride
    yield 8 * step**2 - slope**2
    yield -2 * slope * stride
    yield -(stride**2)


def wheel_checks(checks, wheel_modulus):
    """Both grids equal 1 modulo the wheel, whereas all short sums exceed 1."""
    small = {(h, sign): 2**h + sign for h, sign in checks if h <= 2048}
    residue = wheel_modulus % fmpz(prod(small.values()))
    removed = {key for key, value in small.items() if residue.gcd(value) >= 2**93}
    print("Divisors excluded by the wheel", len(removed), sorted(removed)[:6])
    return [pair for pair in checks if pair not in removed]


def independent_minimum(step, y0, start, slope, stride, h, sign):
    """Rebuild the closest table by direct division at six points and interpolation."""
    modulus = (fmpz(1) << h) + sign
    y, dy, z, dz, jump = (v % modulus for v in (y0, 2 * step, start, slope, stride))

    def label(i, j):
        return (2 * (y + dy * i) ** 2 - (z + dz * i + jump * j) ** 2) % modulus

    def rounded(n):
        return int(((n % modulus) << 64) // modulus)

    center = label(0, 0)
    down = label(1, 0) - center
    right = label(0, 1) - center
    cross = rounded(label(1, 1) - center - down - right)
    vertical = rounded(label(2, 0) - center - 2 * down)
    horizontal = rounded(label(0, 2) - center - 2 * right)
    c, r, v = map(rounded, (center, right, down))
    columns = np.arange(COLUMNS, dtype=np.uint64)
    top = columns * r + (columns * (columns - 1) // 2) * horizontal
    best = (WORD, 0, 0)
    for i in range(ROWS):
        left = (c + i * v + (i * (i - 1) // 2) * vertical) % WORD
        row = top + left + columns * ((i * cross) % WORD)
        distances = np.minimum(row, -row)
        j = int(np.argmin(distances))
        best = min(best, (int(distances[j]), i, j))
    distance, i, j = best
    value = label(i, j)
    exact = int((min(value, modulus - value) << 64) // modulus)
    print("Interpolated minimum, row, column, exact distance there", distance, i, j, exact)
    return distance


def scan_grid(scan, checks, parameters, start, slope):
    step, y0, _, k, _ = parameters
    stride = 8 * step * k
    table = [fractions(scan, c, checks) for c in coefficients(step, y0, start, slope, stride)]
    i, j = ROWS - 1, COLUMNS - 1
    error = 2 * (1 + i + j + i * i + i * j + j * j)
    near = []
    for (h, sign), coeff in zip(checks, zip(*table), strict=True):
        distance = scan.closest((c_uint64 * 6)(*coeff), ROWS, COLUMNS)
        # For a short match, n mod (2^h ± 1) < 2^93.
        ceiling = 1 << max(0, 158 - h)
        near.append((distance - error - ceiling, distance, h, sign))
    print("Smallest clearances, distance, h and sign", sorted(near)[:5])
    clearance, best, h, sign = min(near)
    other = independent_minimum(step, y0, start, slope, stride, h, sign)
    assert abs(best - other) < error + error // 2
    return clearance


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 130
    started = process_time()
    checks, bits = periods()
    with TemporaryDirectory() as tmp:
        scan = compile_scan(tmp)
        small_checks(scan)
        wheel_modulus, density = wheel()
        fresh(density, bits)
        params = fixed_parameters(wheel_modulus)
        copy_start, copy_slope = fixed_copy(params, prime_pool())
        checks = wheel_checks(checks, wheel_modulus)
        original = scan_grid(scan, checks, params, params[2], 8 * params[0])
        # The composite copy explicitly preserves all residues at these small h.
        extra = [(h, sign) for h, sign in checks if h * (2 if sign == 1 else 1) > 1000]
        print("Original and additional copy scans", len(checks), len(extra))
        copy = scan_grid(scan, extra, params, copy_start, copy_slope)
        assert original > 0 and copy > 0
    print("CPU seconds excluding compiler", round(process_time() - started, 3))
