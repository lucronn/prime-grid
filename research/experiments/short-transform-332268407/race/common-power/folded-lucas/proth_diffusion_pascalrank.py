"""Check the finite section ranks of the square series and its Pascal transform."""

from math import isqrt
from time import process_time

from flint import ctx

from proth_diffusion_pascal import PLANS, literal_series, shift
from proth_diffusion_recode import impose
from proth_eta import COUNT, DEPTH
from proth_eta_field import LIMIT, multiply, scale, theta


def check_towers():
    """Cross-multiply the two ratios for every odd lift at each tested level."""
    checks = nonempty = 0
    for level in range(2, 9):
        modulus = 1 << level
        for a in range(1, 2 * modulus, 2):
            c = (a + modulus) * pow(3, -1, 2 * modulus) % (2 * modulus)
            upper = {n for n in theta(level + 1, a) if n % 3}
            lower = {n for n in theta(level, a) if n % 3}
            left = multiply(upper, scale(theta(level, c), 3))
            right = multiply(lower, scale(theta(level + 1, c), 3))
            assert left == right
            checks += 1
            nonempty += bool(left)
    print("Lift identities, nonempty, truncation", checks, nonempty, LIMIT)


def square_row(size):
    """Count the positive odd/even coordinates in 17 mod 24."""
    top = 24 * (size - 1) + 17
    parity = bytearray(size)
    for x in range(1, isqrt(top) + 1, 2):
        if x % 3:
            for y in range(1, isqrt(top - x * x) // 4 + 1):
                if y % 3:
                    parity[(x * x + 16 * y * y) // 24] ^= 1
    return parity


def pascal(row):
    """Two disjoint subset sums in the rotated order, by binary butterflies."""
    size = len(row)
    offset = shift(size)
    result = bytearray(size)
    for lo, hi in ((0, offset), (offset, size)):
        work = bytearray(size)
        for i in range(lo, hi):
            work[i] = row[i - offset]
        step = 1
        while step < size:
            for base in range(0, size, 2 * step):
                for i in range(base, base + step):
                    work[i + step] ^= work[i]
            step *= 2
        for i in range(lo, hi):
            result[i - offset] = work[i]
    return result


def packed(bits):
    return sum(bit << i for i, bit in enumerate(bits))


def check_transfer(raw, transformed, width, precision):
    """Check each output section using the polynomial columns before clearing."""
    b = -5 * pow(3, -1, width) % width
    # The exponent of (1+y) outside the finite numerator matrix.
    weight = ((-5 - 3 * b) // width) * pow(3, -1, precision) - 1
    expected = [0] * width
    for i in range(width):
        degree = (b - i) % width
        column = 0
        for h in range(precision):
            if raw[h * width + i]:
                # y^h (1+y)^(weight-h) by Lucas, truncated at precision.
                column ^= sum(
                    1 << (h + k) for k in range(precision - h) if k & ~(weight - h) == 0
                )
        if i <= b:
            column ^= column << 1
        for j in range(degree + 1):
            if j & ~degree == 0:
                carry, r = divmod(i + j, width)
                expected[r] ^= column << carry
    for r, value in enumerate(expected):
        assert value % (1 << precision) == packed(
            transformed[r : width * precision : width]
        )


def full_rank_at(row, width, shifts):
    """First number of high-word columns giving full row rank, by online elimination."""
    basis = {}
    previous = 0
    size = (1 + shifts) * width
    mask = (1 << size) - 1
    for high in range(len(row) // width):
        word = packed(row[width * high : width * (high + 1)])
        previous = ((previous << width) | word) & mask
        impose(basis, [previous])
        if len(basis) == size:
            return high + 1
    raise AssertionError((width, shifts, len(basis)))


def ranks():
    size = 1 << 18
    raw = square_row(size)
    transformed = pascal(raw)
    assert packed(transformed[:4096]) == literal_series(4096)
    for d in range(1, 9):
        width = 1 << d
        check_transfer(raw, transformed, width, 32)
        values = [
            full_rank_at(row, width, shifts)
            for row in (raw, transformed)
            for shifts in (0, 1)
        ]
        for columns, extra in zip(values, (1, 2, 2, 3), strict=True):
            assert columns <= extra * (1 + 16 * width**3)
        print("D, full rank columns for F, shifted F, B, shifted B", width, values)


def target():
    """Compare the precision budget in units of 2^(2*DEPTH), without large arrays."""
    d = 83_048_206
    assert 4 * d + 5 == 2 * DEPTH + 25
    for plan in PLANS:
        label = ((plan[0] + 1) * (COUNT // 64) - 1 - shift(COUNT)) % COUNT
        # The opening length is strictly between label and label+1 in these units.
        assert 1 << 25 < label < (1 << 26) - 1
        assert d + 1 < 2 * DEPTH
        assert 4 * (d + 1) + 5 > 2 * DEPTH + 26
        print("Opening label, rank exponent, index bits", label, d, 2 * DEPTH + 26)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    check_towers()
    ranks()
    target()
    print("CPU seconds", round(process_time() - start, 4))
