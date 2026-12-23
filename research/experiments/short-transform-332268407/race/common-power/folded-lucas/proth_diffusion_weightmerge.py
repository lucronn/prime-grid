"""Combine reciprocal requests and telescope whole weight levels over F_2."""

from math import isqrt
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_bridge import L
from proth_diffusion_scalar import monomials, power
from proth_diffusion_stripfrontcheck import raw_series
from proth_diffusion_trunc import ODDS
from proth_diffusion_weightsections import in_delta, inverse_terms
from proth_diffusion_weighttrace import PADDING, state, trace_polynomials
from proth_diffusion_weighttracecheck import evaluator, symbolic_branch
from proth_eta import EXPONENT
from proth_eta_paths import substitute

INVERSE_CLASSES = {64: (15, 31), 128: (31, 39)}


def reciprocal_trace(stride):
    """Project the reciprocal before summing all eight theta conjugates."""
    limit = 85 + stride * (203 - 64)
    size = limit // stride + 2
    unit = sum(1 << (x * x - 1) for x in range(1, isqrt(size) + 1, 2))
    reciprocal = power(unit, -1, size)
    result = 0
    for y in range(1, isqrt(limit + stride) + 1, 2):
        last = (limit - y * y) // stride
        for residue in INVERSE_CLASSES[stride]:
            first = (residue * y * y + 1) % 64 - 1
            for k in range(first, last + 1, 64):
                if reciprocal >> (k + 1) & 1:
                    degree = y * y + stride * k
                    assert degree > 0
                    result ^= 1 << degree
    return in_delta(result, limit + 1)


def correction(j):
    """Remove the square series from R_j, keeping all eight root branches."""
    square_row = (0, 1 << (j % 2), 0, 0, 0, 0)
    rows = state(j + 2)
    assert square_row in rows
    return rows - {square_row}


def merged_prefix(j):
    """Reconstruct the entire polynomial using only the terminal section."""
    assert 2 <= j <= 7
    rows = correction(j)
    assert all(s == h == 0 for _, s, _, _, _, h in rows)
    assert max(2 * d + x + 3 * y + 7 * z for d, _, x, y, z, _ in rows) == 5
    stride = 64 << j
    top = 85 + 5 * stride // 2
    last = top // stride
    # raw_series stores R_0 at offset four. The omitted S term becomes
    # S or S^2 after sectioning, according to the parity of j.
    result = 0
    square_scale = 1 << (j % 2)
    for a in ODDS:
        branch = raw_series(a, (last << j) + PADDING + 1)[1]
        for k in range(last + 1):
            square = k > 0 and square_scale * isqrt(k // square_scale) ** 2 == k
            if int(branch[(k << j) + PADDING]) == square:
                continue
            for y in range(1, isqrt(top - stride * k) + 1, 2):
                if y % 32 in (a, 32 - a):
                    result ^= 1 << (y * y + stride * k)
    low = sum(1 << (1 + (1 << i)) for i in range(4, j + 6, 2))
    return in_delta(result, top + 1) ^ low


SPREAD = tuple(bytes((byte >> bit) & 1 for bit in range(8)) for byte in range(256))


def expand_delta(poly, width):
    """Recursively evaluate the eight residue classes at Delta(x^8)."""
    if not poly or poly == 1:
        return poly
    if width <= 128:
        return substitute(poly, width)
    parts = [0] * 8
    for e in monomials(poly):
        parts[e % 8] |= 1 << (e // 8)
    short = (width + 7) // 8
    keep = (1 << width) - 1
    squares = range(1, isqrt(width - 1) + 1, 2)
    result = 0
    for part in reversed(parts):
        product = 0
        if result:
            for y in squares:
                product ^= result << (y * y)
        value = expand_delta(part, short)
        data = value.to_bytes((value.bit_length() + 7) // 8, "little")
        expanded = int.from_bytes(b"".join(SPREAD[byte] for byte in data), "little")
        result = (product ^ expanded) & keep
    return result


def samples(polynomial, count):
    """Sample P(Delta)/q = psi(x) H(Delta(x)) at x^1024h with x=q^8."""
    assert all(e % 8 == 1 for e in monomials(polynomial))
    width = 1024 * (count - 1) + 1
    keep = (1 << width) - 1
    compressed = sum(1 << (e // 8) for e in monomials(polynomial))
    result = expand_delta(compressed, width)
    # Multiply by psi and sample the multiples of 1024 a byte at a time.
    product = 0
    for y in range(1, isqrt(8 * width) + 1, 2):
        product ^= result << ((y * y - 1) // 8)
    data = (product & keep).to_bytes((width + 7) // 8, "little")
    return sum((byte & 1) << h for h, byte in enumerate(data[::128]))


def check_samples(inverse, prefixes, count):
    """Compare powers of Delta with the original separate requests."""
    assert max(prefixes) <= 7  # All indices are 1 mod 8192.
    assert samples(inverse, count) == inverse_terms(count)
    size = 128 * count
    coefficient = evaluator(trace_polynomials(), size)
    totals = [0] * max(prefixes)
    for h in range(count):
        height = 128 * h
        radius = isqrt(height // 16) + 2
        levels = [0] * max(prefixes)
        for u in range(-radius, radius + 1):
            if not u:
                continue
            step = u & -u
            j = step.bit_length() - 1
            if j >= len(levels):
                continue
            index = (height - 16 * u * u - u) // step
            if index >= -1:
                levels[j] ^= coefficient(j, 1, index)
        cumulative = 0
        for j, bit in enumerate(levels):
            cumulative ^= bit
            totals[j] |= cumulative << h
    for j, polynomial in prefixes.items():
        assert samples(polynomial, count) == totals[j - 1]
    print("Inverse and cumulative comparisons", count, len(prefixes) * count)


def terminal():
    """Verify the periodic state and read all physical offsets at small heights."""
    assert EXPONENT == 2 * L + 5
    assert state(8) == state(10) and correction(6) == correction(7)
    for gap, offset, height in ((32, 1, 29), (64, 15, 64)):
        assert (gap**2 - 32 * height) * 64 > 2 * gap * offset and L >= 6
    bits = {}
    for a in ODDS:
        residues = {sign * a * d % 32 for d in (1, 3, 5, 7) for sign in (-1, 1)}
        branch = symbolic_branch(6, a, 65) >> PADDING
        for h in range(1, 65):
            bit = ((branch >> h) & 1) ^ (isqrt(h) ** 2 == h)
            divisors = (d for d in range(1, h + 1, 2) if h % d == 0)
            assert bit == sum(d % 32 in residues for d in divisors) % 2
            bits[a, h] = bit
    assert bits[1, 29] == 0
    print("Terminal bits, ones, target", len(bits), sum(bits.values()), bits[1, 29])


def predictor():
    """Control for using the inverse piece alone on the 2 mod 3 progression."""
    bits = inverse_terms(8192)
    table = [[0, 0], [0, 0]]
    for h in range(2, 8192, 3):
        table[int(fmpz(1 + 8192 * h).is_prime())][(bits >> h) & 1] += 1
    assert table == [[1149, 1117], [235, 229]]
    print("Composite and prime counts by inverse bit", table)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    inverse = reciprocal_trace(64) ^ reciprocal_trace(128)
    assert (inverse.bit_length() - 1, inverse.bit_count()) == (10113, 240)
    print("Inverse degree, terms", inverse.bit_length() - 1, inverse.bit_count())
    prefixes = {j: merged_prefix(j) for j in range(2, 8)}
    assert (prefixes[2].bit_length() - 1, prefixes[2].bit_count()) == (513, 37)
    print("First two levels", list(monomials(prefixes[2])))
    for j, polynomial in prefixes.items():
        print(
            "Levels, degree, terms",
            j,
            polynomial.bit_length() - 1,
            polynomial.bit_count(),
        )
    check_samples(inverse, prefixes, 545)
    terminal()
    predictor()
    print("CPU seconds", round(process_time() - start, 4))
