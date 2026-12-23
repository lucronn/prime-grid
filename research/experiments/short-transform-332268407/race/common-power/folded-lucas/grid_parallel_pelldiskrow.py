"""Base-four weights for the shifted disk row and its paired column."""

from math import isqrt
from time import process_time

import gmpy2 as gmp
from flint import arb, ctx, nmod_poly

from grid_parallel_pelldisk import SHIFT, M, build_z
from grid_parallel_pelldiskendpoint import polynomial, stride, substitute
from grid_parallel_pelldisketa import inverse_unit, multiply, power, theta
from grid_parallel_pelldiskfold import direct_count
from grid_parallel_pelldiskjump import fraction_power, left_rows
from grid_parallel_pelldiskseries import series


def row_word(j, size):
    """Coefficients of 1,x,x² after dividing the j-th row weight by the common unit."""
    d = 2 * (size - 4) // 15
    index, remainder = divmod((d - j) % size, 4)
    low_bits = (size // 4 - 1) // 3
    threes = index & (index >> 1) & low_bits
    if remainder < 2:
        word = 0 if threes else 3
    else:
        # XOR low bits of all digits preceding the first 3 from the high end.
        bits = (index & low_bits) >> threes.bit_length()
        word = 1 << (bits.bit_count() % 2)
    return word << (j > d)


def kernel_offsets(m):
    """Enumerate the reduced-control offsets in increasing order."""
    assert m >= 1

    def allowed(digits):
        if digits == 0:
            yield 0
            return
        for prefix in allowed(digits - 1):
            for digit in (0, 1, 2):
                yield 4 * prefix + digit

    for index in allowed(m - 1):
        for low in (0, 1, 3, 5, 6):
            yield 8 * index + low


def digit_sections(g, first, m, count):
    """Apply one eight-way section followed by m−1 base-four sections."""
    c = nmod_poly([1, 1, 1], 2)
    remaining = count * 4 ** (m - 1)
    target, offset = divmod(first, 8)
    value = stride(g * c**3, 8, offset, remaining)
    for _ in range(m - 1):
        remaining //= 4
        target, offset = divmod(target, 4)
        value = stride(value * c, 4, offset, remaining)
    assert target == 0
    return value


def check_row(m, count):
    size = 4 ** (m + 1)
    d = 2 * (size - 4) // 15
    words = [row_word(j, size) for j in range(size)]
    nonzero = sum(bool(word) for word in words)
    assert nonzero == size // 2 + 2 * 3**m

    # Compare to the original, unpaired endpoint expansion in u.
    x = multiply(2, fraction_power(3, -1, 1, count), count)
    common = multiply(
        fraction_power(1 ^ x, -13, 15, count),
        fraction_power(1 ^ x ^ power(x, 2, count), -1, 3, count),
        count,
    )
    basis = [multiply(common, power(x, i, count), count) for i in range(3)]
    values = [0] * 8
    for j in range(8):
        for i in range(3):
            if j >> i & 1:
                values[j] ^= basis[i]
    for pos, actual in enumerate(left_rows(size, count)):
        expected = sum(((values[word] >> pos) & 1) << j for j, word in enumerate(words))
        assert actual == expected

    # Pair residues 2j and 2j+3, including the wrap from L+1 to 1.
    half = size // 2
    offsets = set(kernel_offsets(m))
    assert len(offsets) == 5 * 3 ** (m - 1)
    paired = 0
    for j in range(half):
        carry, other = divmod(2 * j + 3, size)
        weight = words[2 * j] ^ (words[other] << carry)
        expected = 0
        if (d // 2 - j) % half in offsets:
            expected = 3 << (j > d // 2)
        assert weight == expected
        paired += bool(weight)
    assert paired == len(offsets)
    print(
        "Width, unpaired support, paired support, checked row coefficients",
        size,
        nonzero,
        paired,
        size * count,
    )


def right_unit(length):
    """Compute z(x)/x and psi(z(x)) using the inverse of lambda, on reduced grids."""
    assert length <= 8191
    x = nmod_poly([0, 1], 2)
    u = x.mul_low((1 + x).inverse_series_trunc(length), length)
    unit = polynomial(inverse_unit(theta(), length), length)
    normalized = (1 + x).mul_low(substitute(unit, u, length), length)
    ratio = normalized.inverse_series_trunc(length)
    z = x.mul_low(ratio, length)
    psi = nmod_poly([], 2)
    for j in range(isqrt(2 * length) + 1):
        psi[j * (j + 1) // 2] = 1
    return ratio, substitute(psi, z, length)


def reduced(step, shift, count):
    """Compute the row from just the selected g coefficients, then decode all marks."""
    m = (step.bit_length() - 5) // 2
    assert step == 16 * 4**m and m > 0 and m % 2 == 0
    spacing = step // 8
    index, rem = divmod(step - shift - 15, 120)
    assert rem == 0
    first = (step + shift - 17) // 120
    length = first + (count - 1) * spacing + 1
    x = nmod_poly([0, 1], 2)
    ratio, psi = right_unit(max(length, count))
    denominator = (psi * (1 + x) ** 2).inverse_series_trunc(length)
    g = ratio.pow_trunc(index, length).mul_low(denominator, length)
    offsets = list(kernel_offsets(m))
    packed = nmod_poly([], 2)
    for t in range(count):
        target = first + spacing * t
        packed[t] = sum(int(g[target - k]) for k in offsets if k <= target) % 2
    assert digit_sections(g, first, m, count) == packed

    # Check by literal powering and again by enumeration of positive circle pairs.
    kernel = (1 + x + x**2) ** ((step // 4 + 2) // 6)
    assert [i for i, b in enumerate(kernel.coeffs()) if b] == offsets
    full = g.mul_low(kernel, length)
    u = polynomial(theta(), count)
    image = u.mul_low((1 + u).inverse_series_trunc(count), count)
    marks = substitute(packed, image, count).mul_low(series(count) ** 2, count)
    for t in range(count):
        assert packed[t] == full[first + spacing * t]
        assert marks[t] == direct_count(shift + step * (1 + 15 * t)) % 2
    print(
        "Step, shift, labels, first terms, later terms",
        step,
        shift,
        count,
        sum(k <= first for k in offsets),
        len(offsets),
    )


def prize():
    """Read the deciding leading digits of floor((B+K−17)/960) without building B."""
    z = build_z()
    m = (M - 4) // 2
    digits = m - 1
    first_three = 308_871
    shift = 2 * (digits - first_three)
    assert shift > SHIFT - 6 and z % 15 == 0
    leading = (gmp.mpz(4) ** first_three + (z >> (shift - SHIFT + 6))) // 15
    prefix = leading.digits(4).zfill(first_three)
    assert prefix == "01" * 154_434 + "023"
    # Count prefixes below the first forbidden digit using their base-three ranks.
    admitted = 3 * gmp.mpz(prefix[:-1], 3) + 3
    assert 8 * admitted == gmp.mpz(3) ** first_three + 5 * 3**2
    # The whole support is five offsets for each allowed leading word.
    log3 = arb(3).log()
    log5 = arb(5).log()
    later = digits * log3 + log5
    first = (digits - first_three) * log3 + log5 + arb(int(admitted)).log()
    for name, value, binary, decimal in (
        ("First", first, 263_256_566, 79_248_123),
        ("Later", later, 263_256_569, 79_248_123),
    ):
        b = value / arb(2).log()
        d = value / arb(10).log()
        assert binary < b < binary + 1 and decimal < d < decimal + 1
        print(name, "log2 and log10 of indexed coefficients", float(b), float(d))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for this replay")
    start = process_time()
    ctx.threads = 1
    ctx.prec = 160
    for m, count in ((2, 64), (4, 16), (6, 4)):
        check_row(m, count)
    for step, shift, count in (
        (256, 1, 64),
        (256, 241, 64),
        (4096, 1, 8),
        (4096, 3841, 8),
        (65536, 1, 1),
    ):
        reduced(step, shift, count)
    prize()
    print("CPU seconds", round(process_time() - start, 3))
