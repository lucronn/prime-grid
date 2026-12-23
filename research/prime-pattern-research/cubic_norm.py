"""Primitive norm controls and two Euler-product transformations for cubic twists."""

from collections import Counter
from math import gcd, isqrt

from cubic_unit import local_bit
from dyadic import N_BITS
from eta import euler, seventh, stretch
from eta_sections import power
from overlap_check import factor
from primitive import multiply
from structure import primes_through


def representations(n):
    for y in range(1, isqrt(n//3)+1, 2):
        x = isqrt(n-3*y*y)
        if x*x+3*y*y == n:
            assert x % 4 == 2 and x % 3
            yield x, y


def oriented_symbol(x, y, parts, c):
    """Exponent of the cubic symbol in μ₃ with sqrt(-3) = -x/y mod p."""
    exponent = 0
    for p, e in parts:
        assert p % 3 == 1 and y % p and c % p
        root = (-x*pow(y, -1, p)) % p
        omega = (root-1)*pow(2, -1, p) % p
        assert (1+omega+omega*omega) % p == 0
        value = pow(c, (p-1)//3, p)
        exponent += e*(1, omega, omega*omega % p).index(value)
    return exponent % 3


def ordinary_two(parts):
    for p, e in parts:
        if p % 3 == 2 or pow(2, (p-1)//3, p) == 1:
            if e % 2:
                return False
        elif e % 3 == 2:
            return False
    return True


def pentagonal(length):
    for i in range(-isqrt(length)-1, isqrt(length)+2):
        degree = i*(3*i-1)//2
        if degree < length:
            yield degree, (-1 if i % 2 else 1)


def section(length):
    coeff = [0]*length
    exponents = list(pentagonal(4*length))
    for i, a in exponents:
        for j, b in exponents:
            degree = i+3*j
            if degree % 4 == 1 and degree < 4*length:
                coeff[degree//4] += a*b
    return coeff


def norm_controls():
    limit = 2**16
    length = len(range(7, limit, 24))
    primes = primes_through(isqrt(limit))
    series = multiply(stretch(euler(length), 3, length), stretch(euler(length), 4, length))
    full = seventh(length)
    signs = section(length)
    counts = Counter()
    examples = {}
    for i, n in enumerate(range(7, limit, 24)):
        parts = factor(n, primes)
        points = list(representations(n))
        primitive = [(x, y) for x, y in points if gcd(x, y) == 1]
        special = sum(y % 3 == 0 for _, y in points)
        ordinary = len(points)-special
        filtered = sum(y % 3 != 0 for _, y in primitive)
        assert len(points) % 2 == (full >> i) & 1
        assert signs[i] == 2*special-ordinary
        assert ordinary % 2 == (series >> i) & 1 == ordinary_two(parts)
        assert filtered % 2 == local_bit(parts, 2, True)
        counts["inputs"] += 1
        counts["ordinary ones"] += ordinary % 2
        counts["primitive ones"] += filtered % 2
        counts["U ones"] += local_bit(parts, 2)
        if (ordinary-filtered) % 2:
            counts["changes"] += 1
            examples.setdefault((ordinary % 2, filtered % 2), n)
        if n >= 8192:
            continue
        for c in range(1, 17):
            count = 0
            if gcd(c, n) == 1:
                for x, y in primitive:
                    code = oriented_symbol(x, y, parts, c)
                    assert (code+oriented_symbol(x, -y, parts, c)) % 3 == 0
                    if c == 2:
                        assert bool(code) == bool(y % 3)
                    count += bool(code)
                    counts["conjugate pairs"] += 1
            assert count % 2 == local_bit(parts, c, True)
            counts["twists"] += 1
    assert local_bit([(7, 3)], 2) and not local_bit([(7, 3)], 2, True)
    print("norm checks", dict(counts), "ordinary vs primitive", examples)


def series_controls(length):
    mask = 2**length-1
    base = euler(length)
    three = stretch(base, 3, length)
    four = stretch(base, 4, length)
    nine = stretch(base, 9, length)
    excluded = multiply(four, power(nine, 3, length)) << 1
    assert multiply(three, four) & mask == (seventh(length) ^ excluded) & mask
    delta = (power(base, 24, length) << 1) & mask
    delta3 = stretch(delta, 3, length)
    assert multiply(delta, delta3) & mask == stretch(delta ^ delta3, 4, length)
    ratio = multiply(three, power(base, -3, length)) & mask
    w = power(ratio, 3, length)
    assert w == (1 ^ multiply(delta, stretch(w, 4, length))) & mask
    # Invert Δ by the triangular coefficient table, independently of Lagrange inversion.
    columns = 1
    remaining = ratio
    found = 0
    inverse = pow(3, -1, 2**length.bit_length())
    for j in range(length):
        bit = (remaining >> j) & 1
        assert bit == ((4*j+inverse) & j == j)
        if j & ~0x222 == 0:
            assert bit == 1
        if bit:
            found += 1
            remaining ^= columns
        columns = multiply(columns, delta) & mask
    assert remaining == 0
    free = len(range(1, N_BITS-6, 4))
    print("Euler, modular and conversion series, length, support, target free bits",
          length, found, free)


if __name__ == "__main__":
    norm_controls()
    series_controls(4096)

