"""Replay the odd-square scalar tower and the noncancellation witnesses over F2."""

from fractions import Fraction
from math import isqrt
from statistics import median
from time import process_time

from flint import ctx, fmpz, nmod_poly

from grid_parallel_pelldisketa import multiply
from grid_parallel_pelldisklog import series, theta, triangular_series

ONE = nmod_poly([1], 2)
T = ONE.left_shift(1)
FACTORS = (1, 5, 7, 13, 23)


def next_multiplier(b, strip, size):
    """Lift one quadratic level using the given precision for the next B and H."""
    h = len(b)
    c = ONE if h == 0 else b[-1].left_shift((1 << (h - 1)) - 1).truncate(size)
    rhs = c.pow_trunc(2, size).left_shift(1).truncate(size)
    if h == 0:
        assert rhs == T
    else:
        assert rhs.mul_low(1 + strip, size) == strip.left_shift(1 << h).truncate(size)
    strip = rhs
    term = rhs
    while not term.is_zero():
        term = term.pow_trunc(2, size)
        strip += term
    assert strip + strip.pow_trunc(2, size) == rhs
    value = c.left_shift(1).mul_low((1 + strip).inverse_series_trunc(size), size)
    square = value.pow_trunc(2, size)
    assert c.mul_low(T + square, size) == value
    assert square.mul_low(1 + strip, size) == strip.left_shift(1).truncate(size)
    return value, strip


def scalar_tower(width, report=False):
    """Produce B and P from the zero-constant quadratic branches in t."""
    b = []
    strip = None
    size = width
    while size > 1:
        value, strip = next_multiplier(b, strip, size)
        b.append(value)
        size //= 2

    p = [ONE] * (len(b) + 1)
    active = []
    for h in reversed(range(len(b))):
        size = width >> h
        correction = b[h].pow_trunc(2, size + 1).right_shift(1)
        assert (not correction.is_zero()) == ((1 << h) * ((2 << h) - 1) < width)
        if not correction.is_zero():
            active.append(h)
        p[h] = p[h + 1].pow_trunc(2, size).mul_low(1 + correction, size)
        assert theta(p[h]) == p[h + 1].pow_trunc(2, size).mul_low(correction, size)
    if report:
        print("Scalar levels, active Ψ factors", len(b), sorted(active))
    return b, p


def direct_masks(width):
    """Mark each scale independently in x² + 8y² = 1 + 8r."""
    masks = [0] * width
    for y in range(1, isqrt(width - 1) + 1):
        bit = y & -y
        for x in range(1, isqrt(8 * (width - y * y) - 7) + 1, 2):
            masks[y * y + (x * x - 1) // 8] ^= bit
    return masks


def reduced(width):
    b, p = scalar_tower(width, report=True)
    delta = series((i * i for i in range(1, isqrt(width - 1) + 1, 2)), width)
    assert p[0].compose_mod(delta, ONE.left_shift(width)) == triangular_series(width)
    masks = direct_masks(width)
    scales = isqrt(width - 1).bit_length()
    comparisons = eligible = 0
    for subset in range(1, 1 << scales, 2):
        r = series((4**j for j in range(scales) if (subset >> j) & 1), width)
        product = r.mul_low(p[0], width)
        for h, coefficient in enumerate(b, 1):
            size = width >> h
            even = nmod_poly(r.coeffs()[::2], 2)
            odd = nmod_poly(r.coeffs()[1::2], 2)
            r = even + coefficient.mul_low(odd, size)
            numerator = r.mul_low(p[h], size)
            assert numerator == nmod_poly(product.coeffs()[:: 1 << h], 2)
            expected = [(mask & subset).bit_count() & 1 for mask in masks[:: 1 << h]]
            actual = numerator.compose_mod(delta.truncate(size), ONE.left_shift(size))
            assert actual == nmod_poly(expected, 2)
            comparisons += size
            eligible += sum((1 + (8 << h) * i) % 240 == 17 for i in range(size))
    print(
        "Subsets, coefficients checked, disk congruence checks",
        1 << (scales - 1),
        comparisons,
        eligible,
    )


def triangular_psi(width):
    """Prior triangular elimination from grid_parallel_pelldisklog.shifted_sections."""
    delta = sum(1 << (i * i) for i in range(1, isqrt(width - 1) + 1, 2))
    remainder = sum(int(c) << i for i, c in enumerate(triangular_series(width).coeffs()))
    psi = 0
    basis = 1
    for i in range(width):
        if (remainder >> i) & 1:
            psi |= 1 << i
            remainder ^= basis
        basis = multiply(basis, delta, width)
    assert remainder == 0
    return psi


def benchmark(width):
    scalar = []
    triangular = []
    for _ in range(3):
        start = process_time()
        _, p = scalar_tower(width)
        middle = process_time()
        packed = triangular_psi(width)
        stop = process_time()
        scalar.append(middle - start)
        triangular.append(stop - middle)
        assert packed == sum(int(c) << i for i, c in enumerate(p[0].coeffs()))
    print(
        "Ψ width, scalar ms, triangular ms", width, 1000 * median(scalar), 1000 * median(triangular)
    )


def avoid_intervals():
    """Intersect the five rational constraints ||f x|| ≤ 13/50 on the half circle."""
    limit = Fraction(13, 50)
    intervals = [(Fraction(0), Fraction(1, 2))]
    for f in FACTORS:
        if f > 1:
            assert fmpz(f).is_prime() and pow(-2, (f - 1) // 2, f) == f - 1
        new = []
        for low, high in intervals:
            for n in range(f + 1):
                left = max(low, (n - limit) / f)
                right = min(high, (n + limit) / f)
                if left <= right:
                    new.append((left, right))
        intervals = new
    centers = (Fraction(0), Fraction(1, 6), Fraction(1, 4))
    for (low, high), c in zip(intervals, centers, strict=True):
        assert c - Fraction(1, 80) <= low <= c <= high <= c + Fraction(1, 80)
    print("No-hit intervals", [(str(low), str(high)) for low, high in intervals])


def square_root(n, h):
    """Return one square root modulo 2^(h+3), starting from the root 1 mod 4."""
    s = 1
    for i in range(3, h + 3):
        if ((s * s - n) >> i) & 1:
            s += 1 << (i - 1)
    assert (s * s - n) % (8 << h) == 0
    return s


def witnesses():
    small = []
    for h in range(2, 17):
        half = 2 << h
        for x in (3, 9, 15, 33):
            n = x * x + 8
            assert fmpz(n).is_prime()
            s = square_root(n, h)
            root = min(s, 2 * half - s)
            if n < half * (2 * root - half):
                small.append(n)
                break
        else:
            raise AssertionError(f"Missing small witness at h={h}")
    print("Small witness primes for h=2..16", small)
    largest = 0
    for h in range(17, 257):
        half = 2 << h
        s = square_root(17, h)
        power = 1
        while True:
            for f in FACTORS:
                u = power * f
                root = min(u * s % (2 * half), -u * s % (2 * half))
                if 25 * root > 13 * half:
                    break
            else:
                power *= 5
                assert power * power < half
                continue
            break
        n = 17 * u * u
        assert (root * root - n) % (4 * half) == 0
        assert n < half * (2 * root - half)
        largest = max(largest, u)
    print("Large witness checks through h, largest multiplier", h, largest)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    reduced(4096)
    avoid_intervals()
    witnesses()
    benchmark(4096)
    benchmark(8192)
    print("CPU seconds", process_time() - start)
