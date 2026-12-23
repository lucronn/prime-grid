"""Exact scalar transfer of the elliptic Fourier coefficients over F_2."""

from functools import cache
import json
from math import isqrt

from verify import branch, euler, power, product, section


def move(bits, shift):
    if shift >= 0:
        return bits << shift
    return bits >> -shift


def symmetric(row, n):
    period = 2 * (len(row) - 1)
    n %= period
    return row[min(n, period - n)]


@cache
def units(exponent, step, size):
    geometric = sum(1 << k for k in range(0, size, step))
    return product(power(euler(size), exponent, size), geometric, size)


def source(d, n, size, offset):
    result = 0
    bound = size + offset + d
    for ell in range(1, 2 + isqrt(2 * bound), 2):
        unit = units(12 * (1 - d), 2 * d * ell, bound)
        second = units(-12 * d, 4 * d * ell, bound)
        for signed in (ell, -ell):
            shift = (d + 1 + ell ** 2) // 2 - n * signed + d * (ell - 1)
            result ^= move(unit, shift + offset)
            if n % 2:
                shift = 3 * d // 2 + 2 * ell ** 2 - 2 * n * signed + 2 * d * (ell - 1)
                result ^= move(second, shift + offset)
    return result & ((1 << size) - 1)


def step(previous, d, stop, offset):
    # Rows store coefficients of q^(-offset),...,q^(stop-1).
    span = 2 * stop + 2 * offset + d + 4
    heat = []
    for n in range(d // 2 + 1):
        total = 0
        for k in range(-isqrt(span), isqrt(span) + 1):
            total ^= symmetric(previous, n - k) << (k * k)
        heat.append(total & ((1 << span) - 1))
    row = []
    for n in range(d + 1):
        numerator = symmetric(heat, n) << offset
        for ell in range(1, 2 + isqrt(span), 2):
            kernel = units(-24 * d, 4 * d * ell, span)
            for signed in (ell, -ell):
                shift = ell ** 2 - 2 * n * signed + d * (2 * ell - 1)
                if shift >= span:
                    continue
                other = symmetric(heat, n - signed)
                numerator ^= move(product(kernel, other, span), shift + offset)
        size = stop + offset
        value = section(numerator) ^ source(d, n, size, offset)
        row.append(value & ((1 << size) - 1))
    assert row[0] == 0
    return row


def recover(row, j, stop, offset):
    d = len(row) - 1
    size = stop + offset
    total = 0
    for h in range(1 + isqrt(2 * size)):
        triangle = h * (h + 1) // 2
        total ^= (symmetric(row, h - j) ^ symmetric(row, -1 - h - j)) << triangle
    theta = 0
    a = 2 * j + 1
    radius = 2 + isqrt(size // (2 * d))
    for k in range(-radius, radius + 1):
        theta ^= 1 << (2 * d * k ** 2 + a * k)
    total = product(total, product(theta, power(euler(size), -3, size), size), size)
    return total


def check_unfold(previous, row, stop, offset):
    # Multiply by B_i(v)^2, then remove the source. Completing the
    # square in the incoming sum gives the second independent expression.
    d = len(row) - 1
    size = stop + 2 * offset
    radius = isqrt(2 * size + 2 * d) + 2
    linear = [value ^ source(d, n, stop + offset + d, offset)
              for n, value in enumerate(row)]
    for n in range(d + 2):
        lhs = rhs = 0
        for ell in range(-radius, radius + 1):
            shift = (2 * d + 2) * ell * ell - 2 * n * ell
            lhs ^= move(symmetric(linear, n - 2 * ell), shift + offset)
            shift = (d + 1) * ell * ell - 2 * n * ell
            if shift >= 2 * size:
                continue
            for k in range(-radius, radius + 1):
                rhs ^= move(symmetric(previous, n - ell - k), shift + k * k + 3 * offset)
        assert (lhs ^ section(rhs)) % (1 << size) == 0


def check(levels=5, precision=48):
    offset = 1 << levels
    stops = [precision + 2 * offset] * (levels + 1)
    for i in range(levels, 0, -1):
        stops[i - 1] = 2 * stops[i] + (1 << i) + 4
    row = [0, 0]
    results = []
    for i in range(1, levels + 1):
        d = 1 << i
        previous = row
        row = step(previous, d, stops[i], offset)
        check_unfold(previous, row, precision, offset)
        for j in range(d):
            a = 2 * j + 1
            signed_pairs = branch(d, a, precision)[2]
            shift = (a * a - 1) // (8 * d)
            expected = signed_pairs << (offset - shift)
            actual = recover(row, j, precision, offset)
            assert expected == actual, (i, j, bin(expected ^ actual))
        results.append({"level": i, "offset_sequences": d, "precision": precision})
    return results


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
