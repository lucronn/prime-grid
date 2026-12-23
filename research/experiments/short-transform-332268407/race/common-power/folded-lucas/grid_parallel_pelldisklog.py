"""Check the normalized odd-square sections of the shifted disk over F2."""

from math import isqrt
from time import process_time

import gmpy2 as gmp
from flint import ctx, fmpz, nmod_poly

from grid_parallel_pelldisk import SHIFT, M, T, build_z
from grid_parallel_pelldisketa import multiply, power
from grid_parallel_pelldiskfold import direct_count


def series(indices, width):
    coefficients = [0] * width
    for i in indices:
        coefficients[i] ^= 1
    return nmod_poly(coefficients, 2)


def square_series(width):
    return series((i * i for i in range(1, isqrt(width - 1) + 1)), width)


def triangular_series(width):
    last = (isqrt(8 * width - 7) - 1) // 2
    return series((i * (i + 1) // 2 for i in range(last + 1)), width)


def theta(f):
    return f.derivative().left_shift(1)


def lambert(width, modulus, residue):
    """Logarithmic derivative of the product on two odd residue classes."""
    coefficients = bytearray(width)
    for start in (residue, modulus - residue):
        for d in range(start, width, modulus):
            if d % 2:
                for i in range(d, width, d):
                    coefficients[i] ^= 1
    return nmod_poly(list(coefficients), 2)


def raw_marks(width):
    """Check the Lambert description and match the compressed marks against circles."""
    lam = square_series(8 * width)
    fifth = series((5 * i * i for i in range(1, isqrt((8 * width - 1) // 5) + 1)), 8 * width)
    lam += fifth
    divisor = lambert(8 * width, 5, 1)
    assert lam.mul_low(1 + lam + lam.pow_trunc(2, 8 * width), 8 * width) == divisor
    compressed = square_series(width).mul_low(triangular_series(width), width)
    checked = marks = primes = 0
    for n in range(17, 8 * width, 240):
        bit = int(compressed[(n - 1) // 8])
        prime = int(fmpz(n).is_prime())
        assert bit == int(divisor[n]) == direct_count(n) % 2
        assert prime <= bit
        checked += 1
        marks += bit
        primes += prime
    print("Divisor coefficients, circles, marks, primes", 8 * width, checked, marks, primes)
    return compressed


def shifted_sections(compressed, width):
    """Build Ψ(t) by triangular substitution and apply the two short shifted sections."""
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
    a = sum(1 << (4**r) for r in range(width.bit_length()) if 4**r < width)
    for step, shift in ((16, 1), (256, 241)):
        stride, offset = step // 8, (shift - 1) // 8
        count = width // stride
        unit = multiply(a, power(psi, shift, width), width)
        result = 0
        for j in reversed(range(count)):
            bit = (unit >> (offset + stride * j)) & 1
            result = multiply(result, delta, count) ^ bit
        for j in range(count):
            assert (result >> j) & 1 == int(compressed[offset + stride * j])
        print("Step, shift, all coefficients after substitution", step, shift, count)


def sections(compressed, width):
    """Check the scalar recurrence against independently selected coefficients in z."""
    psi = triangular_series(width)
    d = nmod_poly([], 2)
    checked = gap = squares = 0
    h = 0
    while width > 1:
        stride = 1 << h
        p = nmod_poly(psi.coeffs()[::stride], 2)
        u = nmod_poly(compressed.coeffs()[::stride], 2)
        a = square_series(width)
        w = a + a.pow_trunc(2, width)
        assert (d + a).mul_low(p, width) == u
        assert h > 1 or d.is_zero()
        bound = 2 * stride - 1
        assert p.truncate(bound) == 1
        if bound < width:
            assert p[bound] == 1
        strip = lambert(width, 4 * stride, bound)
        assert strip.mul_low(p, width) == theta(p)
        for n in range(1, min(bound, width)):
            if (1 + 8 * stride * n) % 240 == 17:
                square = isqrt(n) ** 2 == n
                assert int(u[n]) == int(d[n]) ^ square
                gap += 1
                squares += square
        checked += width
        numerator = theta(d) + w.mul_low(strip + w, width)
        even = d + numerator.mul_low((1 + strip).inverse_series_trunc(width), width)
        assert theta(even).is_zero()
        d = nmod_poly(even.coeffs()[::2], 2)
        width //= 2
        h += 1
    print(
        "Levels, scalar coefficients, in-gap disk checks, square corrections",
        h,
        checked,
        gap,
        squares,
    )


def finite_witnesses():
    """For each small level, certify a marked exponent below the conjugate gap."""
    witnesses = []
    for h in range(2, 23):
        half = 1 << (h + 1)
        s = 1
        for bit in range(3, h + 3):
            if ((s * s - 17) >> bit) & 1:
                s += 1 << (bit - 1)
        assert s * s % (4 * half) == 17
        for u in (1, 3):
            b = min(u * s % (2 * half), -u * s % (2 * half))
            n = 17 * u * u
            if n < b * b - (half - b) ** 2:
                assert (n - b * b) % (4 * half) == 0
                assert (
                    sum(
                        isqrt(n - 8 * y * y) ** 2 == n - 8 * y * y
                        for y in range(1, isqrt(n // 8) + 1)
                    )
                    % 2
                )
                witnesses.append(u)
                break
        else:
            raise AssertionError(f"Missing witness at level {h}")
    print("Witness multipliers for h = 2 through 22", witnesses)


def cutoff():
    """Exclude every square v via the smallest root of the fixed low bits."""
    d = M - SHIFT
    z = build_z()
    inverse = gmp.mpz(1)
    precision = 3
    while precision < d:
        precision = min(2 * precision - 2, d)
        product = gmp.f_mod_2exp(z * inverse * inverse, precision + 1)
        inverse = gmp.f_mod_2exp((inverse * (3 - product)) >> 1, precision)
        assert gmp.f_mod_2exp(z * inverse * inverse, precision) == 1
    root = gmp.f_mod_2exp(z * inverse, d - 1)
    root = min(root, (1 << (d - 1)) - root)
    assert gmp.f_mod_2exp(root * root, d) == z
    largest = z + ((1 + 15 * (T - 1)) << d)
    assert root * root > largest
    h = (M + 26) // 2
    remaining = SHIFT - 3 - h
    assert remaining > 0 and largest.bit_length() + remaining == h + 1
    print("Root bits, maximum square-root bits", root.bit_length(), gmp.isqrt(largest).bit_length())
    print("Cutoff, skipped zero sections, largest index bits", h, remaining, h + 1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    width = 1 << 15
    marks = raw_marks(width)
    shifted_sections(marks, 2048)
    sections(marks, width)
    finite_witnesses()
    cutoff()
    print("CPU seconds", process_time() - start)
