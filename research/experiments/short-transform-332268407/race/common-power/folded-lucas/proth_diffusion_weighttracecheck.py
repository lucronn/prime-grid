"""Controls for the weight traces, target projections and collision counts."""

from collections import Counter
from functools import cache
from math import isqrt
from time import process_time

from flint import ctx, nmod_poly

from proth_diffusion_bridge import L
from proth_diffusion_scalar import monomials, multiply, power
from proth_diffusion_shiftfree import PRIMES
from proth_diffusion_slope import direct
from proth_diffusion_stripfrontcheck import digit_rows, raw_series
from proth_diffusion_trunc import ODDS, root_units
from proth_diffusion_weighttrace import PADDING, state, trace_polynomials
from proth_eta import EXPONENT
from proth_eta_paths import substitute


def symbolic_branch(j, a, size):
    """Expand the Cartier result from the three algebraic roots in T."""
    result = 0
    precision = size + 20
    for degree, *exponents in state(j + 2):
        unit = 1
        for e, (valuation, series) in zip(
            exponents, root_units(a, precision), strict=True
        ):
            degree += e * valuation
            unit = multiply(unit, power(series, e, precision), precision)
        assert degree >= -16
        result ^= unit << (degree + 16)
    assert not result % (1 << (16 - PADDING))
    result >>= 16 - PADDING
    full = size + PADDING
    packed = substitute(result % (1 << full), full)
    delta = sum(1 << (x * x - 1) for x in range(1, isqrt(full) + 1, 2))
    return multiply(packed, power(delta, -PADDING, full), full)


def evaluator(tables, size):
    """Expand positive and negative Delta powers with FLINT, shifting by four."""
    delta = nmod_poly(
        [int(isqrt(i + 1) ** 2 == i + 1 and i % 2 == 0) for i in range(size + PADDING)],
        2,
    )
    exponents = {
        i - PADDING
        for table in tables
        for row in table.values()
        for i in monomials(row)
    }
    powers = {-1: delta.inverse_series_trunc(size + PADDING)}
    current = nmod_poly([1], 2)
    for i in range(1, max(exponents) + 1):
        current = current.mul_low(delta, size + PADDING)
        if i in exponents:
            powers[i] = current

    @cache
    def coefficient(j, a, n):
        assert n % 2 and -PADDING <= n < size
        r = n * pow(a * a, -1, 64) % 64
        index = j if j < 6 else 6 + j % 2
        result = 0
        for k in monomials(tables[index][r]):
            e = k - PADDING
            if e <= n:
                result ^= int(powers[e][n - e])
        return result

    return coefficient


def verify_tables(coefficient):
    checks = 0
    for j in range(8):
        for a in ODDS:
            actual = symbolic_branch(j, a, 1024)
            for n in range(-3, 1024, 2):
                assert coefficient(j, a, n) == (actual >> (n + PADDING) & 1)
                checks += 1
    assert all(263 % d for d in range(2, isqrt(263) + 1))
    for j in (0, 1):
        assert coefficient(j, 1, 7) != coefficient(j, 1, 263)
    assert coefficient(1, 1, 257) == 1
    print("Independent Laurent comparisons", checks)


def digit_check():
    """Build each projected series directly from all legal digit weights."""
    limit = 512
    rows = digit_rows(limit)
    checks = 0
    for a in ODDS:
        _, prefactor, inverse = raw_series(a, limit)
        level = prefactor
        actual = [nmod_poly([], 2) for _ in range(9)]
        for x, row in enumerate(rows):
            shift = (16 - a) * x
            if shift >= limit:
                break
            for j in range(9):
                if x % (1 << j):
                    break
                for k in row:
                    degree = shift + 16 * k
                    if degree >= limit:
                        break
                    actual[j] += level.left_shift(degree)
            level = level.mul_low(inverse, limit - shift)
        for j, observed in enumerate(actual):
            step = 1 << j
            predicted = nmod_poly([], 2)
            for t in range(-limit, limit + 1, step):
                degree = 16 * t * t + a * t
                if degree < limit:
                    predicted += prefactor.left_shift(degree)
            assert observed.truncate(limit) == predicted.truncate(limit)
            checks += limit
    print("Digit projection coefficients", checks)


def reduced_models(coefficient):
    """Sum the signed frequencies, retaining n=-1 and the separate origin."""
    checks = ones = negative = 0
    for a in ODDS:
        for h in range(1, 129):
            height = 256 * h
            j = (height & -height).bit_length() - 1
            answer = coefficient(j, a, height >> j)
            radius = isqrt(height // 16) + 2
            for t in range(-radius, radius + 1):
                if not t:
                    continue
                delta = t & -t
                if height % delta or height // delta % 2:
                    assert 16 * t * t + a * t > height + 4
                    continue
                n = (height - 16 * t * t - a * t) // delta
                if n >= -1:
                    bit = coefficient(delta.bit_length() - 1, a, n)
                    answer ^= bit
                    negative += int(n < 0 and bit)
            expected = len(direct(a * a + 64 * height)) % 2
            assert answer == expected, (a, h, answer, expected)
            ones += answer
            checks += 1
    assert (checks, ones, negative) == (1024, 196, 1)
    print("Square comparisons, ones, negative contributions", checks, ones, negative)


def collision_check():
    """Check the gap estimates and all possible other heights at a reduced size."""
    assert EXPONENT == 2 * L + 5
    assert L - 24 - 6 == 166_096_371
    assert 1 + 450 * 65**2 // 32**2 == 1857
    for level in (36, 38, 40):
        R = 1 << level
        H = R * R // 2
        U = R >> 24
        labels = {
            29 * H - 16 * t * t - t: t for t in range(U, 2 * U) if t % 64 in (17, 33)
        }
        assert len(labels) == U // 32
        assert all(n % 64 in (15, 31) for n in labels)
        largest = max(labels)
        smallest = min(labels)
        matches = Counter()
        for a in ODDS:
            for delta in (1, 2):
                for h in range(29 * delta, 65):
                    shift = h * H // delta
                    low = shift - largest
                    high = shift - smallest
                    for sign in (-1, 1):
                        start = (isqrt(64 * delta * low + a * a) - sign * a) // (
                            32 * delta
                        )
                        stop = (isqrt(64 * delta * high + a * a) - sign * a) // (
                            32 * delta
                        )
                        for u in range(start, stop + 1):
                            if u % 2:
                                n = shift - 16 * delta * u * u - sign * a * u
                                if n in labels:
                                    matches[n] += 1
        assert len(matches) == len(labels)
        assert sum(v == 1 for v in matches.values()) >= U // 64
        print(
            "Collision model, arguments, unique",
            level,
            len(labels),
            sum(v == 1 for v in matches.values()),
        )
    assert L - 24 >= 22 and (1 << 22) * (128 - 65) > 18048 * 8192


def signed_class(d):
    return min(d % 32, -d % 32)


def marked_result(j, c, t, primes):
    """Prove a zero by summing the divisor marks over the known part of n."""
    if t % 32 in (3, 29):
        return "residue"
    known = 1
    marks = [int((signed_class(d) < 8) == bool(j % 2)) for d in range(32)]
    for p, w in primes:
        if (c * w - t) % p:
            continue
        valuation = 1
        modulus = p * p
        while (c * pow(2, j - 1, modulus) - t) % modulus == 0:
            valuation += 1
            modulus *= p
        known *= p**valuation
        divisors = [pow(p, i, 32) for i in range(valuation + 1)]
        marks = [sum(marks[d * b % 32] for b in divisors) % 2 for d in range(32)]
    if known == 1:
        return "open"
    if not any(marks[1::2]):
        return "zero"
    rest = -t * pow(known, -1, 32) % 32
    if any(marks[d] != marks[rest * pow(d, -1, 32) % 32] for d in ODDS):
        return "open"
    if all(not marks[d] for d in range(1, 32, 2) if d * d % 32 == rest):
        return "paired"
    for p, w in primes:
        if pow((c * w - t) * known, (p - 1) // 2, p) == p - 1:
            return "paired"
    return "open"


def witness_checks():
    """Verify the zero rules on small complete divisor lists, then use the archive."""
    checks = 0
    for j in (6, 7):
        small = [(p, pow(2, j - 1, p)) for p in PRIMES if p <= 139]
        for n in range(1, 8192, 2):
            c = (n >> (j - 1)) + 1
            t = (c << (j - 1)) - n
            if marked_result(j, c, t, small) == "open":
                continue
            divisors = set()
            for d in range(1, isqrt(n) + 1, 2):
                if n % d == 0:
                    divisors.update((d, n // d))
            assert sum((signed_class(d) < 8) == bool(j % 2) for d in divisors) % 2 == 0
            checks += 1
    print("Checked zero certificates", checks)
    total = Counter()
    assert len(set(PRIMES)) == len(PRIMES) == 383
    for r in range(1, 11):
        j = L - r
        saved = [(p, pow(2, j - 1, p)) for p in PRIMES]
        counts = Counter()
        for t in range(1, isqrt(29 * 4**r // 32) + 1, 2):
            c = 29 * 4**r - 32 * t * t
            assert c > 0
            for u in (t, -t):
                counts[marked_result(j, c, u, saved)] += 1
        print("Target level L minus", r, dict(counts))
        total.update(counts)
    assert total == Counter(zero=212, open=1246, residue=244, paired=246)
    print("Target total", sum(total.values()), dict(total))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    tables = trace_polynomials()
    coefficient = evaluator(tables, 32769)
    verify_tables(coefficient)
    digit_check()
    reduced_models(coefficient)
    collision_check()
    witness_checks()
    print("CPU seconds", round(process_time() - start, 4))
