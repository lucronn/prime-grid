"""Check binary Lambert levels and changes of variables on unary squares."""

from functools import cache
from math import isqrt


LIMIT = 65_536
MASK = (1 << (LIMIT + 1)) - 1


def bits(exponents):
    value = 0
    for exponent in exponents:
        value ^= 1 << exponent
    return value


def product(left, right):
    """Polynomial multiplication over F2, reduced modulo q^(LIMIT+1)."""
    if left.bit_count() > right.bit_count():
        left, right = right, left
    result = 0
    while left:
        term = left & -left
        result ^= right << (term.bit_length() - 1)
        left ^= term
    return result & MASK


def squared(exponents):
    return bits(2 * n for n in exponents if 2 * n <= LIMIT)


def lambert(level, limit=LIMIT):
    half_period = 1 << level
    coefficients = bytearray(limit + 1)
    for d in range(1, limit + 1, 2):
        if d % (2 * half_period) in (half_period + 1, half_period - 1):
            for n in range(d, limit + 1, d):
                coefficients[n] ^= 1
    return [i for i, value in enumerate(coefficients) if value]


def delta(scale):
    return bits(scale * x * x for x in range(1, isqrt(LIMIT // scale) + 1, 2))


def unary(level, residue, scale=1):
    """Scaled squares of signed integers in a single residue class."""
    modulus = 1 << level
    radius = isqrt(LIMIT // scale)
    start = -radius + (residue + radius) % modulus
    return bits(scale * x * x for x in range(start, radius + 1, modulus))


def check_tower():
    previous = lambert(1)
    squares = [x * x for x in range(1, isqrt(LIMIT) + 1)]
    assert bits(previous) == bits(squares) ^ squared(squares)
    assert bits(previous) ^ squared(previous) == delta(1)
    print("Level, total ones, odd ones, control failures, first failure")
    for s in range(2, 11):
        current = lambert(s)
        odd_part = bits(current) ^ squared(current)
        rhs = product(delta(1 << (s - 1)), bits(previous))
        assert product(odd_part, 1 ^ bits(previous)) == rhs
        difference = odd_part ^ rhs
        assert difference
        first = (difference & -difference).bit_length() - 1
        print(s, len(current), odd_part.bit_count(), difference.bit_count(), first)
        if s == 2:
            assert odd_part == product(delta(1), squared(previous))
        previous = current


def check_split():
    checks = 0
    for r in range(2, 9):
        period = 1 << r
        for a in range(1, period, 2):
            first = unary(r + 1, a)
            second = unary(r + 1, a + period)
            assert first ^ second == unary(r, a)
            rhs = product(unary(r, a + period // 2, 2), delta(1 << (2 * r - 1)))
            assert product(first, second) == rhs
            checks += 1
    print("Split products", checks)


def check_mixed():
    checks = 0
    for r in range(3, 9):
        period = 1 << r
        for a in range(3, period, 2):
            sign = 1 if a % 4 == 1 else -1
            u = (a + sign) // 2
            v = (a - sign) // 2
            k = (v & -v).bit_length() - 1
            w = v >> k
            assert 0 < u < a and u % 2 and 1 <= k < r and w % 2
            for m in (1, 5, 5 + period):
                lhs = product(unary(r + 1, m * a), unary(r + 1, m * sign))
                rhs = 0
                for shift in (0, period):
                    odd_factor = unary(r + 1, m * u + shift, 2)
                    even_factor = unary(r + 1 - k, m * w + (shift >> k), 1 << (2 * k + 1))
                    rhs ^= product(odd_factor, even_factor)
                assert lhs == rhs
                checks += 1
    print("Mixed products", checks)


def orbit(level, multiplier):
    modulus = 1 << level
    seen = set()
    value = 1
    while value not in seen:
        seen.add(value)
        image = value * multiplier % modulus
        value = min(image, modulus - image)
    assert value == 1
    return len(seen)


def check_lifts():
    checks = 0
    for r in range(3, 16):
        old = orbit(r, 5)
        assert old == 1 << (r - 2)
        for m in (5, 5 + (1 << r)):
            assert orbit(r + 1, m) == 2 * old
            checks += 1
    print("Lift orders", checks)


def trace_indices(e):
    """Support of P_e(x) by its two-term polynomial recurrence."""
    previous = current = 1
    for _ in range(1, max(e, 1 - e)):
        previous, current = current, (current << 1) ^ previous
    return [i for i in range(current.bit_length()) if (current >> i) & 1]


@cache
def trace_support(s, e):
    """Laurent support of R_s(e) in Delta."""
    if s == 0:
        return frozenset([1])
    support = set()
    for i in trace_indices(e):
        offset = i << (2 * s + 1)
        support.symmetric_difference_update(d - offset for d in trace_support(s - 1, -2 * i))
    return frozenset(support)


def check_trace():
    limit = 8193
    mask = (1 << (limit + 1)) - 1
    odd_squares = delta(1) & mask

    @cache
    def delta_power(d):
        if not d:
            return 1
        scale = d & -d
        return product(delta(scale) & mask, delta_power(d - scale)) & mask

    cumulative = [0] * 7
    compared = outside = diagonal = 0
    print("Depth, odd block terms, minimum and maximum degree")
    for r in range(1, 7):
        step = 1 << (r + 2)
        selected = bits(range(1, limit + 1, step))
        block = set()
        for s in range(1, r + 1):
            offset = 1 << (s + r + 1)
            support = {d + offset for d in trace_support(s - 1, 1 << (r - s + 1))}
            assert min(support) == ((1 << s) - 1) ** 2 + step
            assert max(support) == offset + 1
            assert all(d % 8 == 1 for d in support)
            block.symmetric_difference_update(support)
            polynomial = 0
            for d in support:
                polynomial ^= delta_power(d)
            indices = lambert(s, limit // step)
            odd = bits(step * n for n in indices if n % 2)
            full = bits(step * n for n in indices)
            diff = polynomial ^ product(odd_squares, odd)
            assert not diff & selected
            outside += (diff & mask).bit_count()
            full_selected = selected
            if r == s:
                full_selected = bits(range(1, limit + 1, 2 * step))
            residual = cumulative[s] ^ product(odd_squares, full)
            assert not residual & full_selected
            diagonal += (residual & selected).bit_count()
            compared += selected.bit_count() + full_selected.bit_count()
            cumulative[s] ^= polynomial
        assert min(block) == step + 1 and max(block) == 1 + (1 << (2 * r + 1))
        print(r, len(block), min(block), max(block))
    print("Selected comparisons and mismatches outside the class", compared, outside)
    print("Odd diagonal failures", diagonal)
    assert outside and diagonal


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    check_tower()
    check_split()
    check_mixed()
    check_lifts()
    check_trace()
