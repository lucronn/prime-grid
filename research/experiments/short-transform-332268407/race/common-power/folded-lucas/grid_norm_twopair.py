"""Replay the coefficient scan and signed cyclotomic norm checks in grid_norm_twopair.md."""

from fractions import Fraction
from math import comb
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz_poly

ctx.threads = 1
ctx.prec = 160
PRECISION = 160
MODULUS = 1 << PRECISION
LIMB = (1 << 40) - 1
LIMIT = 1024
X = fmpz_poly([0, 1])


def polynomial(bits, cutoff):
    """Rows indexed by the exponent of c², columns by the exponent of d²."""
    modulus = 1 << bits
    rows = [[0] * (cutoff // 2 + 1 - p) for p in range(cutoff // 2 + 1)]
    for r in range(1, cutoff // 2 + 1):
        denominator = 2 * r
        power = denominator & -denominator
        numerator = comb(2 * r, r) << (2 * r - 2)
        assert numerator % power == 0
        scale = -(numerator // power) * pow(denominator // power, -1, modulus)
        for p in range(r + 1):
            rows[p][r - p] = scale * comb(r, p) ** 2 % modulus
    return rows


def extrema(limbs):
    """Return the smallest positive and negative magnitudes at this precision."""
    order = np.lexsort(limbs)
    nonzero = np.bitwise_or.reduce(limbs)
    count = int(np.count_nonzero(nonzero == 0))
    modulus = 1 << (40 * len(limbs))
    if count == len(order):
        return (modulus, 0, 0), (modulus, 0, 0), count

    def value(i):
        return sum(int(limb[i]) << (40 * k) for k, limb in enumerate(limbs))

    first, last = int(order[count]), int(order[-1])
    d = len(order)
    return (value(first), first + 1, d), (modulus - value(last), last + 1, d), count


def scan():
    rows = polynomial(PRECISION, 170)
    squares = np.arange(1, LIMIT + 1, dtype=np.uint64) ** 2
    bounds = {bits: ((1 << bits, 0, 0), (1 << bits, 0, 0), 0) for bits in (120, 160)}
    checked = 0
    assert (LIMB + 1) * (LIMIT ** 2 + 2) < 1 << 64
    for d in range(1, LIMIT + 1):
        y = d * d
        xs = squares[:d]
        low = np.zeros_like(xs)
        mid = np.zeros_like(xs)
        high = np.zeros_like(xs)
        top = np.zeros_like(xs)
        for row in reversed(rows):
            coefficient = 0
            for entry in reversed(row):
                coefficient = (coefficient * y + entry) % MODULUS
            low = low * xs + (coefficient & LIMB)
            mid = mid * xs + ((coefficient >> 40) & LIMB) + (low >> 40)
            high = high * xs + ((coefficient >> 80) & LIMB) + (mid >> 40)
            top = (top * xs + (coefficient >> 120) + (high >> 40)) & LIMB
            low &= LIMB
            mid &= LIMB
            high &= LIMB
        checked += d
        limbs = (low, mid, high, top)
        for bits, (positive, negative, zeros) in bounds.items():
            first, last, count = extrema(limbs[:bits // 40])
            bounds[bits] = min(positive, first), min(negative, last), zeros + count
    assert checked == LIMIT * (LIMIT + 1) // 2
    for bits, (positive, negative, zeros) in bounds.items():
        print(f"{bits} bits, {checked} unordered pairs, {zeros} zero residues")
        print("positive magnitude, c, d", positive)
        print("negative magnitude, c, d", negative)
        minimum = min(positive, negative)[0]
        print("floor log2 minimum", minimum.bit_length() - 1)
    return bounds


def rational_sum(bits, cutoff, c, d):
    """Compute the constant-term sum over Q before one final modular reduction."""
    total = Fraction(0)
    for r in range(1, cutoff // 2 + 1):
        moment = sum(comb(r, p) ** 2 * c ** (2 * p) * d ** (2 * (r - p))
                     for p in range(r + 1))
        total -= Fraction((1 << (2 * r - 2)) * comb(2 * r, r) * moment, 2 * r)
    modulus = 1 << bits
    return total.numerator * pow(total.denominator, -1, modulus) % modulus


def graeffe(m, bits, j, c, d):
    """Compute the signed real norm modulo 2^(m+bits) using Laurent products."""
    modulus = 1 << (m + bits)
    assert int(2 * c) == 2 * c and int(2 * d) == 2 * d
    coefficients = [0] * (2 * j + 1)
    coefficients[j] = 1
    coefficients[j - 1] = coefficients[j + 1] = int(2 * c)
    coefficients[0] = coefficients[-1] = int(2 * d)
    for _ in range(m - 2):
        even = fmpz_poly(coefficients[::2])
        odd = fmpz_poly(coefficients[1::2])
        product = even ** 2 - X * odd ** 2
        # The Laurent denominator X^j contributes (-1)^j at each step.
        if j % 2:
            product = -product
        coefficients = [int(a) % modulus for a in product.coeffs()]
        coefficients.extend([0] * (2 * j + 1 - len(coefficients)))
    # At the last step the argument is i, a primitive fourth root.
    parts = [sum(coefficients[(j + k) % 4::4]) for k in range(4)]
    assert (parts[1] - parts[3]) % modulus == 0
    return (parts[0] - parts[2]) % modulus


def check_norms(bounds):
    # Compare Laurent products against exact small signed resultants.
    traces = [fmpz_poly([2]), X]
    while len(traces) <= 64:
        traces.append(X * traces[-1] - traces[-2])
    for j in range(2, 64):
        seed = 1 + 6 * X - 10 * traces[j]
        exact = int(traces[64].resultant(seed))
        assert graeffe(8, 320, j, 3, -5) == exact % (1 << 328)
    count = 0
    for bits, cutoff, m, index in ((16, 32, 18, 65), (120, 128, 130, 131),
                                    (160, 170, 162, 173)):
        first_omitted = cutoff + 1
        assert first_omitted - 2 - (first_omitted.bit_length() - 1) >= bits
        half = 1 << (m - 1)
        for j in (index, index + 1):
            assert all(k + min(k * j % half, -k * j % half) > cutoff
                       for k in range(1, cutoff + 1))
            for c, d in ((1, 1), (-3, 10), (1024, -1023)):
                expected = rational_sum(bits, cutoff, c, d)
                assert graeffe(m, bits, j, c, d) == 1 + (expected << m)
                count += 1
    # Dropping the short-relation check would incorrectly accept j=2.
    assert graeffe(18, 16, 2, 1, 1) != 1 + (rational_sum(16, 32, 1, 1) << 18)
    for bits, (positive, negative, zeros) in bounds.items():
        assert zeros == 0
        for sign, (magnitude, c, d) in ((1, positive), (-1, negative)):
            cutoff = 128 if bits == 120 else 170
            residue = sign * magnitude % (1 << bits)
            assert rational_sum(bits, cutoff, c, d) == residue
            m = bits + 1
            assert graeffe(m, bits, cutoff + 3, -d, c) == 1 + (residue << m)
            count += 1
    print("62 signed resultants and", count, "norm congruences passed, j=2 differed")


def check_bounds(bounds):
    positive, negative, _ = bounds[160]
    assert min(positive, negative)[0] > 1 << 138
    assert arb(2).log() * 340 + arb(8193).log() * 128 < 2 ** 11
    assert (32 * 340) ** 8 * 2 ** 11 < 2 ** 123
    assert (2 ** 123 + arb(4 * 256).log()) / arb(2).log() < 2 ** 124
    assert 340 * 2 ** 124 < 2 ** 133
    assert 2 ** 254 - 2 ** 133 * 257 > 256 + 138
    exponent = 332192807
    assert (2 + 3 * ((1 << 26) - 1)) < 1 << 28
    print("first excluded m for the 2+3t grid", exponent + 28 - 138)


if __name__ == "__main__":
    start = process_time()
    bounds = scan()
    check_norms(bounds)
    check_bounds(bounds)
    print(f"CPU seconds {process_time() - start:.3f}")
