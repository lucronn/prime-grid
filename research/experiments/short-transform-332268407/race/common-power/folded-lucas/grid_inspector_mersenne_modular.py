"""Theta denominator removal and field traces for the Mersenne channels."""

import resource
from functools import cache
from math import isqrt

LIMIT = (1 << 16) - 1
MASK = (1 << (LIMIT + 1)) - 1


@cache
def lucas(n):
    """Indices i with U^(n-2i) V^i in the power sum x^n + y^n."""
    if n == 0:
        return frozenset()
    if n == 1:
        return frozenset((0,))
    return lucas(n - 1) ^ frozenset(i + 1 for i in lucas(n - 2))


def trace_polynomial(j):
    """Return the powers of Delta occurring in the level-j trace over F2."""
    terms = {(4**j, -1, 0)}
    for k in range(j, 1, -1):
        result = set()
        for d, a, b in terms:
            power = abs(a - b)
            assert power % 2 == 1 and (power - 1) // 2 in lucas(power)
            for i in lucas(power):
                exponent = min(a, b) + i
                term = (d + exponent * (4**k // 2), power - 2 * i, 2 * exponent)
                result.symmetric_difference_update((term,))
        terms = result
    answer = set()
    for d, a, b in terms:
        answer.symmetric_difference_update((d + a + b,))
    assert min(answer) == 2 ** (j + 1) - 1
    assert max(answer) == (4**j + 5) // 3
    assert all(k % 8 == 7 for k in answer)
    return answer


def squares(j, r, scale=1, limit=LIMIT):
    period = 2 ** (j + 1)
    for n in range(1, isqrt(limit // scale) + 1, 2):
        if (n - r) % period == 0 or (n + r) % period == 0:
            yield scale * n * n


def multiply(series, powers, mask=MASK):
    out = 0
    for exponent in powers:
        out ^= series << exponent
    return out & mask


def product_expansion(j, r):
    """Multiply the j+1 unary factors, with no formal division."""
    series = 1
    scale = 1
    for k in range(j, 1, -1):
        series = multiply(series, squares(k, r + 2**k, scale))
        scale *= 2
        r += 2 ** (k - 1)
    for weight in (scale, 2 * scale):
        series = multiply(series, squares(1, 1, weight))
    return series


def expand_trace(powers):
    """Horner evaluation at Delta^8, multiplied by Delta^7."""
    series = 0
    step = tuple(squares(1, 1, 8))
    for exponent in range(max(powers), 0, -8):
        series = multiply(series, step) ^ int(exponent in powers)
    for weight in (1, 2, 4):
        series = multiply(series, squares(1, 1, weight))
    return series


def direct_quotient(j):
    """Long division of Delta^(T/4) by H_j in the original variable."""
    t = 2**j
    stop = (LIMIT + 1) // (4 * t)
    numerator = sum(1 << n for n in squares(1, 1, t // 4, stop))
    radius = isqrt(stop // t) + 2
    denominator = sum(1 << (t * k * k - k) for k in range(-radius, radius + 1))
    quotient = 0
    for i in range(1, stop + 1):
        if numerator >> i & 1:
            numerator ^= denominator << i
            quotient |= 1 << (4 * t * i - 1)
    return quotient


def pair_counts(j):
    """Direct parity on the entire -1 modulo 4T progression."""
    t = 2**j
    out = 0
    for d in range(t + 1, LIMIT // (t - 1) + 1, 2 * t):
        for e in range(t - 1, LIMIT // d + 1, 2 * t):
            n = d * e
            if (n + 1) % (4 * t) == 0:
                out ^= 1 << n
    return out


def check(j, polynomial):
    t = 2**j
    trace = 0
    progression = sum(1 << n for n in range(4 * t - 1, LIMIT + 1, 4 * t))
    for r in range(1, t, 2):
        left = sum(1 << n for n in squares(j, r))
        right = sum(1 << n for n in squares(j, r + t))
        assert left ^ right == sum(1 << n for n in squares(j - 1, r))
        rhs = multiply(1, squares(j - 1, r + t // 2, 2))
        rhs = multiply(rhs, squares(1, 1, t * t // 2))
        assert multiply(left, squares(j, r + t)) == rhs
        branch = product_expansion(j, r)
        # The divisor has order r², so compare through LIMIT+r².
        stop = LIMIT + r * r
        numerator = sum(1 << n for n in squares(1, 1, t * t, stop))
        assert (
            multiply(branch, squares(j, r, 1, stop), (1 << (stop + 1)) - 1) == numerator
        )
        assert trace & branch == 0
        trace ^= branch
    assert trace == expand_trace(polynomial)
    projected = trace & progression
    assert projected == product_expansion(j, 1) == direct_quotient(j) == pair_counts(j)
    return progression.bit_count(), projected.bit_count()


def main():
    tests = hits = branches = 0
    for j in range(2, 10):
        polynomial = trace_polynomial(j)
        if j <= 7:
            tested, found = check(j, polynomial)
            branches += 2 ** (j - 1)
            tests += tested
            hits += found
        print(j, len(polynomial), min(polynomial), max(polynomial))
        if j <= 5:
            print("Exponents", sorted(polynomial))
    print("Conjugates, projected indices, ones", branches, tests, hits)


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (5, 6))
    main()
