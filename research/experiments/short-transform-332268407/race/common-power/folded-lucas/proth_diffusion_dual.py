"""Trace-dual basis, the normalized theta selector and its axis gaps."""

from math import isqrt
from time import process_time

from flint import ctx

import proth_diffusion_trace_ratio as series
from proth_diffusion_ghost import expand
from proth_eta import EXPONENT


LABELS = (5, 21, 29)


def inverse_rows(hasse):
    """Generate the conjugates H(V)^(-1) X(V)^(-r) by series multiplication."""
    width = len(hasse)
    reciprocal = [1]
    for j in range(1, width):
        value = 0
        for i in range(1, j + 1):
            value ^= series.multiply(hasse[i], reciprocal[j - i])
        reciprocal.append(value)
    eighth = [(8 * i, series.frobenius(v, 8)) for i, v in enumerate(reciprocal)
              if 8 * i < width]
    row = reciprocal
    for _ in range(width):
        yield row
        updated = [0] * width
        for shift, factor in eighth:
            if not factor:
                continue
            for i in range(shift, width):
                updated[i] ^= series.multiply(factor, row[i - shift])
        row = [updated[0]] + [updated[i] ^ updated[i-1] for i in range(1, width)]


def pair(left, right):
    result = 0
    for a, b in zip(left, right):
        result ^= series.multiply(a, b)
    return result


def theta_inverse(values):
    """Invert the normalized theta vector in the multiplicative residue group."""
    width = len(values)
    inverse = [1] + [0] * (width - 1)
    for j in range(width.bit_length() - 1):
        power = [0] * width
        for i, value in enumerate(values):
            target = (pow(1 + 8 * i, 1 << j, 8 * width) - 1) // 8
            power[target] ^= series.frobenius(value, 1 << j)
        combined = [0] * width
        for i, v in enumerate(inverse):
            if not v:
                continue
            for k, w in enumerate(power):
                if w:
                    combined[(i + k + 8*i*k) % width] ^= series.multiply(v, w)
        inverse = combined
    return [inverse[(pow(1 + 8*i, -1, 8 * width) - 1) // 8] for i in range(width)]


def trace_checks():
    t = series.triangular(2)
    reciprocal_t = series.inverse(t)
    y = series.frobenius(t, 8) << 1 & series.MASK
    correction = sum(1 << (2 * n * n) for n in range(1, 12))
    entries = outputs = normal = 0
    for depth in range(8):
        width = 1 << depth
        h = series.hasse_unit(width, y, t)
        primal = list(zip(*series.kernels(h)))[::-1]
        dual = list(zip(*inverse_rows(h)))
        denominators, numerators = series.direct_sections(width)
        raw = [series.multiply(v, reciprocal_t) for v in numerators]
        assert all(series.multiply(t, p) == d for p, d in zip(primal[0], denominators))
        for k, row in enumerate(dual):
            indices = range(width) if width <= 16 else {0, k, width - 1}
            for j in indices:
                assert pair(row, primal[j]) == int(k == j)
                entries += 1
            expected = correction if k == 0 else 0
            if k and not k & (k - 1) and k.bit_length() % 2 == 0:
                expected = series.frobenius(y, k)
            assert pair(row, raw) == expected
            outputs += 1
        theta_dual = theta_inverse(primal[0])
        adjacent = 0
        for j in range(width):
            shifted = [primal[0][(i + j + 8*i*j) % width] for i in range(width)]
            assert pair(theta_dual, shifted) == int(j == 0)
            if j % 4 == 1:
                adjacent ^= pair(primal[0], shifted)
            normal += 1
        if width >= 4:
            assert adjacent == y
    print("Hasse pairings, raw pairings, normal pairings", entries, outputs, normal)


def circle_parity(width, d):
    """Only pairs with second coordinate of exact 2-adic valuation v2(sqrt(8d))."""
    target = 1 + 29 * 8 * width
    count = 0
    for b in range(1, isqrt(target // (8*d)) + 1, 2):
        left = target - 8 * d * b * b
        count += isqrt(left)**2 == left
    return count % 2


def selector_checks():
    size = 29 * 512 + 1
    unit, _ = expand(size)
    queries = ones = 0
    for depth in range(4, 10):
        width = 1 << depth
        for u in range(1, 30):
            assert (unit >> (u * width)) & 1 == 0
        for exponent in range(1, depth, 2):
            d = 1 << exponent
            bit = 0
            for u in LABELS:
                value = (unit >> (u * width - d)) & 1
                if u * width < 2 * d * d:
                    assert value == 0
                bit ^= value
            assert bit == circle_parity(width, d)
            queries += 1
            ones += bit
    for depth in (8, 12, 16, 20, 24):
        width = 1 << depth
        top = 2 << (depth // 2)
        assert top * top == 4 * width and 4 * top < width
        if depth == 8:
            assert (unit >> (2 * top * top - top)) & 1
        result = sum((unit >> ((u - 8) * top // 32)) & 1 for u in (21, 29)) % 2
        assert result == circle_parity(width, top)
        if depth >= 16:
            assert result == 0
    print("Individual shift checks, nonzero bits, top-level checks", queries, ones, 5)


def upper_shifts(high):
    """Remove ten more dyadic shifts for each possible label 5 modulo 8."""
    primes = [p for p in range(3, 80, 2) if all(p % i for i in range(3, isqrt(p) + 1, 2))]
    squares = {p: {i*i % p for i in range(p)} for p in primes}
    for label in (5, 13, 21, 29):
        tested = largest_prime = 0
        for level in range(1, 11):
            power = high - 2 * level
            factor = label << (4 * level - 2)
            bound = isqrt(factor // 2)
            assert power > factor.bit_length()
            offsets = range(-bound + ((bound - 1) % 8), bound + 1, 8)
            tested += len(offsets)
            for prime in primes:
                d = pow(2, power, prime)
                offsets = [j for j in offsets if ((factor - 2*j*j)*d - j) % prime
                           in squares[prime]]
                if not offsets:
                    largest_prime = max(largest_prime, prime)
                    break
            assert not offsets
        print("Label, offsets eliminated, largest prime used", label, tested, largest_prime)


def target():
    b = EXPONENT - 3
    assert b == 332_192_804 and b % 4 == 0
    high = b // 2 + 1
    assert high % 2 == 1 and 2 * high == b + 2
    upper_shifts(high)
    last = high - 22
    assert (last + 1) // 2 == 83_048_191
    print("Exact analytic-window rank is one plus 2 to the power", high)
    print("Largest remaining shift exponent, number of binary A queries",
          last, 3 * ((last + 1) // 2))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    trace_checks()
    selector_checks()
    target()
    print("CPU seconds", round(process_time() - start, 4))
