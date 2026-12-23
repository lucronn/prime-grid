"""Exact cubic sections of the reflected Eisenstein product over F_2."""

from collections import Counter, defaultdict
from math import isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import coefficients, factor


LIMIT = 1024
MASK = (1 << (LIMIT+1))-1
# Coefficient masks of (1+t)^j through t^3, indexed by j modulo four.
TAYLOR = (1, 3, 5, 15)


def full_factor():
    data = defaultdict(list)
    for a in range(1, isqrt(LIMIT)+1, 2):
        bound = isqrt(LIMIT-a*a)//2
        for k in range(-bound, bound+1):
            b = 2*k
            h = b*b + 2*a*b - a*a
            assert h % 8 == 7
            data[a*a + b*b].append(h)
    return data


def times(a, b):
    result = 0
    while b:
        bit = b & -b
        result ^= a << (bit.bit_length()-1)
        b -= bit
    return result & MASK


def stretch(a, scale):
    return sum(1 << (i*scale) for i in range(LIMIT//scale+1) if (a >> i) & 1)


def unary():
    result = [0]*4
    for a in range(1, isqrt(LIMIT)+1, 2):
        mask = TAYLOR[((1-a*a)//8) % 4]
        for j in range(4):
            if (mask >> j) & 1:
                result[j] ^= 1 << (a*a)
    return result


def expand(axis):
    a, first, second, third = axis
    fourth, sixteenth = stretch(a, 4), stretch(a, 16)
    return (a,
            first ^ times(a, fourth),
            second ^ times(first, fourth) ^ times(a, sixteenth),
            third ^ times(second ^ first, fourth) ^ times(a, stretch(first, 4))
            ^ times(first ^ a, sixteenth))


def reflected_product(left):
    right = [stretch(row, 3) for row in left]
    result = [0]*4
    for j in range(4):
        for k in range(j+1):
            result[j] ^= times(left[k], right[j-k])
    return result


def symbolic(data):
    axis = unary()
    computed = expand(axis)
    actual = [0]*4
    for q, exponents in data.items():
        for h in exponents:
            value = TAYLOR[((h+1)//8) % 4]
            for j in range(4):
                if (value >> j) & 1:
                    actual[j] ^= 1 << q
    assert computed == tuple(actual)
    a, first = axis[:2]
    b, b_first = stretch(a, 3), stretch(first, 3)
    z = a ^ b
    assert times(a, b) == stretch(z, 4)
    assert times(first, b) ^ times(a, b_first) == stretch(b, 4)
    reduced = (0, stretch(z, 8), stretch(z, 16) ^ stretch(b, 8),
               stretch(b, 8) ^ stretch(times(z, first ^ b_first) ^ stretch(z, 8)
                                      ^ times(stretch(z, 8), stretch(z, 2)), 4))
    multiples = sum(1 << j for j in range(0, LIMIT+1, 8))
    product = reflected_product(computed)
    assert tuple(row & multiples for row in product) == reduced
    no_axis_carry = reflected_product(expand((a, 0, 0, 0)))
    errors = sum(((u ^ v) & multiples).bit_count() for u, v in zip(product, no_axis_carry))
    assert errors
    print("Factor terms, product series checks, omitted unary corrections",
          sum(map(len, data.values())), 4*(LIMIT//8+1), errors)
    return reduced


def folded_mask(values, period):
    mask = 0
    for exponent, count in values.items():
        if count % 2:
            mask ^= 1 << (exponent % period)
    return mask


def centered_checks(data, shifted, reduced, lower, upper):
    stats = Counter()
    first_lift = None
    for y in range(lower, upper+1, 2):
        full = Counter()
        for j, right in data.items():
            for u in data.get(2*y-3*j, ()):
                for v in right:
                    full[u-3*v] += 1
        counts, wrong_sign, one_side = coefficients(shifted, y)
        assert full == Counter({8*i+2: n for i, n in counts.items()})
        stats["centers"] += 1
        stats["terms"] += full.total()
        stats["negative"] += sum(n for i, n in counts.items() if i < 0)
        if y % 4:
            continue
        expected = 0
        for j, series in enumerate(reduced):
            if (series >> (2*y)) & 1:
                expected ^= TAYLOR[j]
        direct = folded_mask(counts, 4)
        assert expected == direct
        assert folded_mask(full, 32) == sum(((expected >> i) & 1) << (2+8*i) for i in range(4))
        stats["bins"] += 4
        stats["omit reflection"] += (direct ^ folded_mask(wrong_sign, 4)).bit_count()
        stats["one side"] += (direct ^ folded_mask(one_side, 4)).bit_count()
        if y % 16:
            continue
        m = y//16
        active = m % 2 and (isqrt(m)**2 == m or 3*isqrt(m//3)**2 == m)
        assert direct == (15 if active else 0)
        stats["cubic centers"] += 1
        stats["active"] += bool(active)
        if y % 32 == 0:
            lifted = folded_mask(counts, 8)
            stats["next failures"] += lifted.bit_count()
            if lifted:
                first_lift = first_lift or (y, lifted)
    assert min(stats["one side"], stats["omit reflection"], stats["active"]) > 0
    print("Range, counts, first deeper failure", lower, upper, dict(stats), first_lift)


if __name__ == "__main__":
    raw = full_factor()
    reduced = symbolic(raw)
    shifted = factor(LIMIT//4-1)
    centered_checks(raw, shifted, reduced, 2, 128)
    centered_checks(raw, shifted, reduced, 130, 512)
