"""Four leading binomial coefficients of the filtered sphere walk."""

import resource
from functools import cache
from math import comb

# In a binary polynomial, bit i+32*j+1024*k represents a^i b^j t^k.
# The proof bounds the total a,b degree by 24 through t^8.
STRIDE = 32
PLANE = STRIDE**2
RADIAL = 1 << PLANE
PLANE_MASK = RADIAL - 1
MASK = (1 << (9 * PLANE)) - 1
A = 1 << 1
B = 1 << STRIDE
C = 1 ^ A ^ B


def positions(bits):
    while bits:
        bit = bits & -bits
        yield bit.bit_length() - 1
        bits ^= bit


def multiply(left, right):
    if left.bit_count() > right.bit_count():
        left, right = right, left
    result = 0
    for pos in positions(left):
        result ^= right << pos
    return result & MASK


def product(*factors):
    result = 1
    for factor in factors:
        result = multiply(result, factor)
    return result


def inverse(unit):
    assert unit & PLANE_MASK == 1
    result = 1
    for _ in range(8):
        result = 1 ^ multiply(unit ^ 1, result)
    return result


@cache
def power(base, n):
    if n == 0:
        return 1
    if n == 1:
        return base
    if n % 2:
        return multiply(base, power(base, n - 1))
    half = power(base, n // 2)
    return multiply(half, half)


@cache
def branch(readout, positive):
    """Return the prefactor, binomial perturbation and projective map."""
    if readout:
        inv_w = inverse(1 ^ RADIAL)
        x = RADIAL if positive else multiply(RADIAL, power(inv_w, 2))
        y = inv_w
        linear = x ^ y
        perturbation = 0 if positive else multiply(RADIAL**3, power(inv_w, 3))
        prefactor = 1 if positive else inv_w
    else:
        a, b, c = (1 ^ (v << PLANE) for v in (A, B, C))
        abc = product(a, b, c)
        inv_j = inverse((abc ^ 1) >> PLANE)
        bc = multiply(b, c)
        x = (power(bc if positive else inverse(bc), 2) ^ 1) >> PLANE
        y = A
        inv_c = inverse(c)
        z = (multiply(power(b, 3), inv_c) ^ 1) >> PLANE
        linear = x ^ y ^ z
        v = B if positive else multiply(C, inv_c)
        perturbation = product(RADIAL**3, abc, power(v, 4), inv_j)
        prefactor = multiply(b if positive else inv_c, inv_j)
    inv_linear = inverse(linear)
    return (
        prefactor,
        perturbation,
        linear,
        multiply(x, inv_linear),
        multiply(y, inv_linear),
    )


@cache
def gain_series(readout, degree_mod_eight, poly, j):
    """All gains through six from one input polynomial and binomial index."""
    terms = [divmod(i, STRIDE) for i in positions(poly)]
    assert all(a + b <= 8 for b, a in terms)
    result = 0
    for positive in (True, False):
        prefactor, perturbation, linear, x, y = branch(readout, positive)
        value = 0
        for b, a in terms:
            value ^= multiply(power(x, a), power(y, b))
        result ^= product(
            prefactor, power(perturbation, j), power(linear, degree_mod_eight), value
        )
    assert result & PLANE_MASK == 0
    return result >> PLANE


def transfer(readout, degree, poly, gain, j):
    assert 0 <= gain <= 6
    series = gain_series(readout, degree % 8, poly, j)
    return (series >> (PLANE * gain)) & PLANE_MASK


def leading(poly):
    # G sends f(a,b) to (1+a)f(0,a) on the plane a+b+c=1.
    restricted = sum(1 << (i // STRIDE) for i in positions(poly) if i % STRIDE == 0)
    return restricted ^ (restricted << 1)


def project(poly):
    return (1 ^ A) if poly & 1 else 0


def constant_coefficients():
    # The first four eventual constant coefficients are visible at n=8.
    row = [power(B, d) for d in range(4)]
    for n in range(8):
        next_row = [0] * 4
        for d in range(4):
            for gain in range(d + 1):
                for j in range((gain + 1) // 3 + 1):
                    if comb(n, j) % 2:
                        next_row[d] ^= transfer(False, d - gain, row[d - gain], gain, j)
        row = next_row
    return row


def forcing(rows, d, lag, readout=False):
    result = 0
    # Gain zero is handled separately for the walk and included for output.
    for gain in range(0 if readout else 1, min(6, d) + 1):
        source = d - gain
        for j in range((gain + 1) // 3 + 1):
            for offset in range(min(lag, 3, source) + 1):
                if (j | (source - offset)) == d - lag:
                    result ^= transfer(readout, source, rows[source, offset], gain, j)
    return result


def solve():
    initial = constant_coefficients()
    rows = {}
    answers = {}
    for d in range(17):
        for lag in range(min(d, 3) + 1):
            if d == lag:
                poly = initial[d]
            else:
                lower = forcing(rows, d, lag)
                if lag:
                    lower ^= rows[d, lag - 1]
                assert not project(lower)
                poly = lower ^ leading(lower) ^ project(forcing(rows, d, lag + 1))
            assert all(sum(divmod(pos, STRIDE)) <= 8 for pos in positions(poly))
            assert leading(poly) == transfer(False, d, poly, 0, 0)
            rows[d, lag] = poly
        answers[d] = tuple(forcing(rows, d, lag, True) for lag in range(min(d, 3) + 1))
        assert all(bit in (0, 1) for bit in answers[d])
    # Identical complete six-row windows and identical degree modulo eight.
    for d in range(3, 9):
        for lag in range(4):
            assert rows[d, lag] == rows[d + 8, lag]
    assert [answers[i] for i in range(3)] == [(1,), (0, 0), (1, 1, 1)]
    cycle = ("1101", "0010", "1111", "0001")
    for d in range(3, 17):
        assert "".join(map(str, answers[d])) == cycle[d % 4]
    print("Equal six-row windows ending at", 8, 16)
    print("Descending coefficients by d mod 4 for d >= 3", cycle)
    return answers


def direct_check(answers):
    # Independent calculation in the group ring of three periods of 64.
    width = 64
    powers = [1]
    for _ in range(width - 1):
        powers.append(powers[-1] ^ (powers[-1] << 1))
    support = {(0, width - 1, 0)}
    outputs = []
    for n in range(48):
        bits = 0
        following = set()
        for a, b, c in support:
            bits ^= powers[(2 * a - b) % width] ^ powers[(-2 * a - b - 1) % width]
            plus = (b, (2 * a + 3 * c + 1) % width, (2 * a - c) % width)
            minus = (b, (-2 * a + 3 * c) % width, (-2 * a - c - 1) % width)
            following.symmetric_difference_update((plus, minus))
        assert (bits & -bits) == 1 << (n + 1)
        outputs.append(bits >> (n + 1))
        support = following
    checks = 0
    for d in range(16):
        start = 2 * d + 2
        assert start + d < len(outputs) and start + 2 * d + 1 < width
        values = [(outputs[start + i] >> d) & 1 for i in range(d + 1)]
        for lag, expected in enumerate(answers[d]):
            degree = d - lag
            actual = sum(comb(degree, i) * values[i] for i in range(degree + 1)) % 2
            assert actual == expected
            checks += 1
            for i in range(d + 1):
                values[i] ^= actual * (comb(start + i, degree) % 2)
    print("Direct heights and leading coefficients", len(outputs), checks)


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (5, 6))
    direct_check(solve())
