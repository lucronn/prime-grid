"""Direct rank controls for the merged theta products in Delta coordinates."""

from collections import defaultdict
from functools import cache
from math import isqrt
from time import process_time

from flint import ctx, nmod_poly

from proth_diffusion_recode import impose
from proth_diffusion_scalar import down, monomials, multiply, power, square
from proth_eta import EXPONENT
from proth_eta_paths import substitute


def raw(size, bits):
    """Group even squares by residue, then visit every possible odd coordinate."""
    modulus = 1 << bits
    bound = (size - 1) * modulus + 1
    even = defaultdict(list)
    for y in range(4, isqrt(bound) + 1, 4):
        even[y * y % modulus].append(y * y)
    result = 0
    for x in range(1, isqrt(bound) + 1, 2):
        for z in even[(1 - x * x) % modulus]:
            degree = (x * x + z - 1) // modulus
            if degree < size:
                result ^= 1 << degree
    return result


def inverse_terms(size):
    """Sample the four residue classes of the reciprocal terms at multiples of 128."""
    precision = 16 * size
    triangle = [0] * precision
    for k in range(isqrt(2 * precision) + 1):
        if k * (k + 1) // 2 < precision:
            triangle[k * (k + 1) // 2] = 1
    partitions = nmod_poly(triangle, 2).inverse_series_trunc(precision)
    result = 0
    radius = (isqrt(8 * size) + 2) | 1
    for delta, residues in ((1, (17, 33)), (2, (1, 57))):
        for u in range(-radius, radius + 1, 2):
            if u % 64 not in residues:
                continue
            first = 16 * delta * u * u + u - 1
            assert first % 8 == 0
            stride = 16 // delta
            for k in range((first // 8 + stride - 1) // stride, size):
                if partitions[stride * k - first // 8]:
                    result ^= 1 << k
    return result


@cache
def inverse_unit(size):
    unit = sum(1 << (i * i - 1) for i in range(1, isqrt(size) + 1, 2))
    return power(unit, -1, size)


def in_delta(bits, size):
    """Decompose f(q) = a(q)^2 + Delta(q) b(q)^2 and recurse on a,b."""
    if size <= 1 or not bits:
        return bits
    even = down(bits)
    odd = down(multiply(bits >> 1, inverse_unit(size), size - 1))
    return square(in_delta(even, (size + 1) // 2)) | (
        square(in_delta(odd, size // 2)) << 1
    )


def section_rank(series, size, d):
    width = 1 << d
    rows = [0] * width
    for i in monomials(series):
        j, r = divmod(i, width)
        assert i < size
        rows[r] |= 1 << j
    basis = {}
    impose(basis, rows)
    return len(basis)


def controls(size):
    full = raw(size, 13)
    inverse = inverse_terms(size)
    assert full & 63 == 32
    assert inverse & 15 == 10
    samples = [full, inverse, full ^ inverse, raw(size, 16), raw(size, 20)]
    for i, bits in enumerate(samples):
        result = in_delta(bits, size)
        assert substitute(result % (1 << 512), 512) == bits % (1 << 512)
        ranks = [section_rank(result, size, j) for j in range(1, 7)]
        print("Series, ranks", i, ranks)
        assert ranks == [2, 4, 8, 16, 32, 64]


def parameters():
    for s in (13, 83_048_203):
        d = (EXPONENT + 4 - 3 * s) // 3
        assert 2 * s + 3 * d <= EXPONENT - s + 4
        print("Modulus bits, rank exponent, input exponent", s, d, 2 * s + 3 * d)
    assert 3 * 110_730_933 + 1 - 3 < 332_192_800


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    controls(8192)
    parameters()
    print("CPU seconds", round(process_time() - start, 4))
