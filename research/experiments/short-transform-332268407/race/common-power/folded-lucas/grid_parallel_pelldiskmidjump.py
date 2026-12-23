"""Dissect the fixed paired query twice by three and count its surviving terms."""

from math import isqrt

from flint import arb, arb_mat, ctx, nmod_poly

from grid_parallel_pelldisk import M
from grid_parallel_pelldiskendpoint import substitute
from grid_parallel_pelldisklog import series, square_series, triangular_series
from grid_parallel_pelldisklowlog import scalar_tower
from grid_parallel_pelldiskmid import WIDTH
from grid_parallel_pelldiskmidseries import primary

# Rows R, S, V, W. Columns are the next base-four digit, least significant first.
SECTIONS = (
    (1, 0, -1, -1),
    (2, -1, 0, -1),
    (3, 2, 1, 0),
    (1, -1, -1, -1),
)


def accepted(n):
    state = 0
    while n:
        n, digit = divmod(n, 4)
        state = SECTIONS[state][digit]
        if state < 0:
            return False
    return True


def selected_count(digits):
    """Count multiples of three below the base-four word of repeated twos."""
    step = arb_mat(24, 24)
    for state, row in enumerate(SECTIONS):
        for remainder in range(3):
            for less in (0, 1):
                start = 6 * state + 2 * remainder + less
                for digit, target in enumerate(row):
                    if target < 0:
                        continue
                    end = 6 * target + 2 * ((remainder + digit) % 3)
                    if digit < 2 or (digit == 2 and less):
                        end += 1
                    step[start, end] += 1
    total = step**digits
    return sum(total[0, i] for i in range(1, 24, 6))


def power(unit, numerator, denominator, length):
    """Raise an ordinary unit to a binary-adic exponent through a finite prefix."""
    modulus = 1 << (length - 1).bit_length()
    exponent = numerator * pow(denominator, -1, modulus) % modulus
    return unit.pow_trunc(exponent, length)


def scales(step, length):
    return series(
        (step * 4**i for i in range(length.bit_length()) if step * 4**i < length),
        length,
    )


def jump(length):
    """Return Delta/T and G(Delta)/T in X=T^8, using only the four local states."""
    x = nmod_poly([0, 1], 2)
    root = series((3 * i for i in range((length + 2) // 3) if accepted(i)), length)
    unit = x + root.inverse_series_trunc(length)
    marks = (
        x
        + unit.mul_low(scales(9, length), length)
        + root.left_shift(2).truncate(length)
    )
    return unit, marks


def check_series():
    length = 8192
    root = power(1 + scales(1, length), -1, 3, length)
    assert all(int(root[n]) == accepted(n) for n in range(length))
    for digits in range(1, 10):
        stop = 2 * (4**digits - 1) // 3
        assert selected_count(digits) == sum(accepted(i) for i in range(0, stop, 3))

    delta = series((i * i for i in range(1, isqrt(length - 1) + 1, 2)), length)
    odd = series((i * i for i in range(1, isqrt(length - 1) + 1, 2) if i % 3), length)
    direct = delta.mul_low(square_series(length).pow_trunc(8, length), length)
    single = odd.mul_low(substitute(scales(16, length), odd, length), length)
    assert all(
        int(single[i]) == (int(direct[i]) if i % 3 == 2 else 0) for i in range(length)
    )

    width = length // 8
    unit, marks = jump(width)
    psi = substitute(triangular_series(width), nmod_poly([0, 1], 2) ** 9, width)
    t_over_z = power(psi, 1, 9, width)
    image = t_over_z.pow_trunc(8, width).left_shift(1).truncate(width)
    for poly, expected in ((unit, delta), (marks, direct)):
        actual = t_over_z.mul_low(substitute(poly, image, width), width)
        assert all(int(actual[i]) == int(expected[8 * i + 1]) for i in range(width))
    print("Root, single-jump and double-jump coefficients", length, length, 2 * width)


def check_queries():
    checks = ones = 0
    for q, width in ((4, 32), (6, 16), (8, 16), (10, 8), (12, 4)):
        stride = 1 << (q - 3)
        length = 4 * width * stride
        unit, marks = jump(length)
        weight_length = (length + 8) // 9
        _, tower = scalar_tower(1 << (weight_length - 1).bit_length())
        weights = {}
        for sign in (1, -1):
            target = 1 + ((4 * width + sign) << q)
            weights[sign] = power(tower[0], target, 9, weight_length)
        expected = primary(q, width)
        for j in range(width):
            pivot = (4 * width - 4 * j) << q
            product = marks.mul_low(unit.pow_trunc(pivot, length), length)
            total = 0
            for sign, weight in weights.items():
                stop = stride * (4 * j + sign)
                for d in range(stop // 9 + 1):
                    total ^= int(weight[d]) & int(product[stop - 9 * d])
            assert total == int(expected[j])
            checks += 1
            ones += total
    print("Reduced paired queries and ones", checks, ones)


def prize():
    query = 134_201_400
    assert query == WIDTH - 8 * 2041
    assert 4 * query + 1 == 536_805_601
    assert 4 * (WIDTH - query) == 32 * 2041
    assert M == 332_192_808
    residues = [(4 * query + sign) * pow(2, M - 3, 9) % 9 for sign in (1, -1)]
    assert residues == [2, 4]
    digits = M // 2 + 2
    count = selected_count(digits)
    logarithm = count.log() / arb(2).log()
    assert 204_597_105 < logarithm < 204_597_106
    print("Plus residue after one jump", digits)
    print("After two jumps, log2 count", logarithm)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 100
    check_series()
    check_queries()
    prize()
