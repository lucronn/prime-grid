"""Check single-Frobenius moments via inverse substitution and direct enumeration."""

from time import process_time

from proth_diffusion_trace_ratio import (
    PRECISION,
    direct_sections,
    divide_by_one_plus_w,
    frobenius,
    hasse_unit,
    inverse_unit,
    kernels,
    multiply,
    pair_count,
    triangular,
)


def mu(index):
    return sum(1 << (2 * i) for i in range(index.bit_length()) if (index >> i) & 1)


def denominator(depth):
    """Support of the weight-two moment on the denominator."""
    return {(4**i - 1) // 3 for i in range(depth + 1)}


def quarter_shift(depth):
    """Support of K_{3D/4-1} via the two orientations of a four-cycle."""
    positive = {2, 4, 5}
    negative = positive ^ {1}
    for level in range(3, depth + 1):
        d = 1 << (level - 2)
        common = {4 * d * d + j for j in denominator(level - 1)}
        if d >= 4:
            positive, negative = negative, positive
        positive = common ^ {d * d + j for j in positive}
        negative = common ^ {d * d + j for j in negative}
    return denominator(depth) ^ positive


def product(left, right):
    """Truncated product in W. Each entry is a bitset polynomial in y."""
    width = len(left)
    result = [0] * width
    for i, a in enumerate(left):
        if a:
            for j, b in enumerate(right[:width - i]):
                result[i + j] ^= multiply(a, b)
    return result


def compose(series, argument):
    result = [0] * len(argument)
    for coefficient in reversed(series):
        result = product(result, argument)
        result[0] ^= coefficient
    return result


def eighth_power(series):
    result = [0] * len(series)
    for i in range(0, len(series), 8):
        result[i] = frobenius(series[i // 8], 8)
    return result


def moment_kernel(hasse, power):
    """Solve 1+V=X(W) H^[power](V)^8, then form K(W)."""
    x = divide_by_one_plus_w(eighth_power(hasse))
    twisted = [frobenius(value, power) for value in hasse]
    v = [0] * len(hasse)
    while True:
        evaluated = compose(twisted, v)
        updated = product(x, eighth_power(evaluated))
        updated[0] ^= 1
        if updated == v:
            return divide_by_one_plus_w(product(hasse, evaluated))
        v = updated


def evaluate(bits, argument):
    result = 0
    for degree in range(bits.bit_length() - 1, -1, -1):
        result = multiply(result, argument) ^ ((bits >> degree) & 1)
    return result


def check_power_moments(hasse, power, kernel):
    """Check every monomial input P, by summing over all classes directly."""
    width = len(hasse)
    result = [0] * width
    for row in kernels(hasse):
        twist = frobenius(row[-1], power)
        for degree, value in enumerate(row):
            result[degree] ^= multiply(twist, value)
    assert result == kernel
    for n, value in enumerate(kernel):
        degree = power * mu(n) // 2
        if degree < PRECISION:
            assert value.bit_length() - 1 == degree


def check_square_counts(kernel, power):
    """Evaluate the corrected trace and undo its normalization in s=q^8."""
    width = len(kernel)
    theta = triangular(2)
    y = multiply(2, frobenius(theta, 8))
    correction = 0
    square_tail = 0
    d = 2
    while d < PRECISION:
        square_tail ^= frobenius(y, d)
        if d < width:
            correction ^= kernel[-1 - d] << d
        d *= 4
    if width >= 4:
        degree = power * mu(width - 1) // 2 - 2 * power + 2
        if degree < PRECISION:
            assert correction.bit_length() - 1 == degree
    normalized = evaluate(correction, y) ^ multiply(square_tail, evaluate(kernel[-1], y))
    result = multiply(multiply(theta, frobenius(theta, power)), normalized)

    denominators, numerators = direct_sections(width)
    direct = 0
    for denominator, numerator in zip(denominators, numerators):
        direct ^= multiply(frobenius(denominator, power), numerator)
    assert result == direct
    limit = min((PRECISION - 1) // width + 1, power * (2 * width - 1))
    for h in range(limit):
        assert (result >> (h * width)) & 1 == pair_count(1 + 8 * h * width) % 2
    return limit


def main():
    start = process_time()
    counts = powers = isolated = sharp = 0
    for width in (1, 2, 4, 8, 16, 32):
        hasse = hasse_unit(width, 2, inverse_unit())
        for power in (2, 4, 8, 16):
            kernel = moment_kernel(hasse, power)
            check_power_moments(hasse, power, kernel)
            isolated += check_square_counts(kernel, power)
            counts += 1
            powers += width
            sharp += sum(power * mu(i) // 2 < PRECISION for i in range(width))
            if power == 2:
                depth = width.bit_length() - 1
                expected = denominator(depth)
                assert kernel[-1] == sum(1 << n for n in expected if n < PRECISION)
                if depth >= 2:
                    selected = quarter_shift(depth)
                    assert kernel[3 * width // 4 - 1] == sum(1 << n for n in selected if n < PRECISION)
                    print(f"D={width:2d} quarter-shift support={sorted(selected)}")
    half_depth = 332192804 // 2
    bound = 83048187
    assert 2 * bound + bound.bit_length() <= half_depth - 1
    assert (3 + 29 * pow(2, 332192807, 25)) % 25 == 15
    assert {a * a % 5 for a in range(5)} == {0, 1, 4}
    assert (3 + 29 * pow(2, 93, 137 ** 2)) % 137 == 0
    assert (3 + 29 * pow(2, 93, 137 ** 2)) % (137 ** 2) != 0
    assert pow(-3, 68, 137) == 136
    print(f"{powers} monomial traces, {sharp} exact degree checks, {counts} square series, "
          f"{isolated} isolated coefficients, CPU={process_time() - start:.4f}s")


if __name__ == "__main__":
    main()
