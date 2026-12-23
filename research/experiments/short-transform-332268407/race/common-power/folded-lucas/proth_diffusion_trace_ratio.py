"""Check the theta conjugate kernels, their corrected numerators and Pascal rank."""

from math import isqrt
from time import process_time

# q times a series in s=q^8. Bit i stores the coefficient of s^i.
PRECISION = 257
MASK = (1 << PRECISION) - 1


def multiply(left, right):
    if left.bit_count() > right.bit_count():
        left, right = right, left
    result = 0
    while left:
        bit = left & -left
        result ^= right << (bit.bit_length() - 1)
        left ^= bit
    return result & MASK


def frobenius(series, degree):
    """Raise a binary series to a power of two."""
    result = 0
    while series:
        bit = series & -series
        exponent = (bit.bit_length() - 1) * degree
        if exponent >= PRECISION:
            break
        result |= 1 << exponent
        series ^= bit
    return result


def inverse(series):
    assert series & 1
    tail = series ^ 1
    result = 1
    while tail:
        result = multiply(result, 1 ^ tail)
        tail = frobenius(tail, 2)
    return result


def triangular(argument):
    """T(z) = 1 + z + z^3 + z^6 + ... at an argument of positive order."""
    result = 1
    step = 1
    term = 1
    while term:
        step = multiply(step, argument)
        term = multiply(term, step)
        result ^= term
    return result


def inverse_unit():
    """A(y)=T(y/A(y)^8). Substitution gains at least eightfold precision."""
    unit = 1
    while True:
        updated = triangular((frobenius(inverse(unit), 8) << 1) & MASK)
        if updated == unit:
            return unit
        unit = updated


def hasse_unit(width, y, theta):
    """Compute A(y(1+W))/A(y) directly, using all set bits of A."""
    coefficients = [0] * width
    unit = inverse_unit()
    power = 1
    for exponent in range(unit.bit_length()):
        if unit >> exponent & 1:
            subset = exponent & (width - 1)
            while True:
                coefficients[subset] ^= power
                if not subset:
                    break
                subset = (subset - 1) & exponent
        power = multiply(power, y)
    assert coefficients[0] == theta
    reciprocal = inverse(theta)
    return [multiply(coefficient, reciprocal) for coefficient in coefficients]


def divide_by_one_plus_w(series):
    result = []
    total = 0
    for coefficient in series:
        total ^= coefficient
        result.append(total)
    return result


def kernels(hasse):
    """Return psi(W) X(W)^r mod W^D for r=0,...,D-1."""
    width = len(hasse)
    eighth = [(8 * index, frobenius(value, 8))
              for index, value in enumerate(hasse) if 8 * index < width]
    current = divide_by_one_plus_w(hasse)
    for _ in range(width):
        yield current
        updated = current.copy()
        for shift, coefficient in eighth[1:]:
            if coefficient:
                for index in range(shift, width):
                    updated[index] ^= multiply(coefficient, current[index - shift])
        current = divide_by_one_plus_w(updated)


def extract(kernel, terms):
    result = 0
    for degree, coefficient in terms:
        if degree < len(kernel):
            result ^= multiply(kernel[-1 - degree], coefficient)
    return result


def direct_sections(width):
    """Count positive odd squares and odd-square plus (4n)^2 without a lift."""
    denominators = [0] * width
    numerators = [0] * width
    odd = 1
    while odd * odd < 8 * PRECISION:
        exponent = (odd * odd - 1) // 8
        denominators[exponent % width] ^= 1 << exponent
        even = 4
        while odd * odd + even * even < 8 * PRECISION:
            exponent = (odd * odd + even * even - 1) // 8
            numerators[exponent % width] ^= 1 << exponent
            even += 4
        odd += 2
    return denominators, numerators


def pascal(row):
    """Binomial-basis coefficients by the binary subset transform."""
    stride = 1
    result = list(row)
    while stride < len(result):
        for index in range(len(result)):
            if index & stride:
                result[index] ^= result[index - stride]
        stride *= 2
    return result


def check_matrix(outputs, terms):
    width = len(outputs)
    rows = [pascal([outputs[(i + r + 8 * i * r) % width] for r in range(width)])
            for i in range(width)]
    leading_degree, leading_value = terms[0]
    boundary = width - 1 - leading_degree
    for column, values in enumerate(zip(*rows)):
        for row, value in enumerate(pascal(values)):
            if row + column > boundary:
                assert value == 0
            if row + column == boundary:
                assert value == leading_value and value != 0
    return max(0, boundary + 1)


def pair_count(number):
    count = 0
    for even in range(4, isqrt(number) + 1, 4):
        remainder = number - even * even
        count += isqrt(remainder) ** 2 == remainder
    return count


def pell_witness(depth):
    """Represent (c + m sqrt(17))/2 by its two integer numerators."""
    width = 1 << depth
    c, m = 2, 0
    for _ in range(depth):
        c, m = (3 * c + 17 * m) // 2, (c + 3 * m) // 2
    if depth % 2 == 0:
        c, m = 4 * c + 17 * m, c + 4 * m
    # Multiply by (4+sqrt(17))^-2 until the two embeddings are balanced.
    while c > 0 and c * c > 64 * width:
        c, m = 33 * c - 136 * m, 33 * m - 8 * c
    c = abs(c)
    assert c * c <= 64 * width and 17 * m * m - c * c == 4 * width
    if m % 17:
        return c, m, 1
    return abs(6 * c - 17 * m), 6 * m - c, 19


def pole_rank(width):
    """Rank of the cyclic array after retaining only the Laurent poles."""
    pairs = 0
    for odd in range(1, 2 * width, 2):
        for even in range(4, 2 * width, 4):
            pairs ^= 1 << (odd * odd + even * even)
    orbit = []
    for index in range(width):
        root = pow(5, index, 4 * width)
        root = min(root, 4 * width - root)
        # After factoring out q^(root^2), only one other denominator
        # term can affect the principal part. Its stride is 2D−root.
        poles = 0
        for k in range(root * root // (8 * width), 0, -1):
            raw_bit = (pairs >> (root * root - 8 * width * k)) & 1
            correction = (poles >> (k + 2 * width - root)) & 1
            poles |= (raw_bit ^ correction) << k
        orbit.append(poles)
    # Expanding the group polynomial at 1 uses the superset transform.
    expansion = pascal(orbit[::-1])[::-1]
    return width - next(i for i, value in enumerate(expansion) if value)


def check_quotients():
    for depth, w in enumerate((1, 3, 3, 5, 1, 15, 1, 9), start=2):
        width = 1 << depth
        number = 1 + 4 * width * w
        assert pair_count(number) % 2 == 1
        assert (2 * width - 1) ** 2 - number > 1
    adjusted = 0
    for depth in range(10, 129):
        width = 1 << depth
        length = 1 << ((depth + 1) // 2 + 4)
        c, m, w = pell_witness(depth)
        adjusted += w == 19
        assert c > 0 and m > 0 and c % 2 == m % 2 == 1 and m % 17
        assert c * c <= 196 * width and c + w < length <= width // 2
        assert 17 * m * m == c * c + 4 * width * w
        assert (2 * width - c) ** 2 - 17 * m * m > (2 * width - 2 * length) ** 2
        if depth <= 16:
            assert pair_count(17 * m * m) % 2 == 1
    ranks = [pole_rank(1 << depth) for depth in range(2, 8)]
    print(f"119 Pell witnesses, {adjusted} adjustments, pole ranks={ranks}")


def main():
    start = process_time()
    theta = triangular(2)
    y = (frobenius(theta, 8) << 1) & MASK
    support = []
    degree = 2
    while degree < PRECISION:
        support.append((degree, frobenius(y, degree)))
        degree *= 4
    correction = 0
    for _, value in support:
        correction ^= value
    assert correction == sum(1 << (2 * n * n)
                             for n in range(1, PRECISION) if 2 * n * n < PRECISION)

    residues = matrices = 0
    for depth in range(8):
        width = 1 << depth
        hasse = hasse_unit(width, y, theta)
        rows = list(kernels(hasse))
        expected_den, expected_num = direct_sections(width)
        for r, row in enumerate(rows):
            denominator = row[-1]
            numerator = extract(row, support) ^ multiply(correction, denominator)
            assert multiply(theta, denominator) == expected_den[r]
            assert multiply(theta, numerator) == expected_num[r]
            residues += 1
        ranks = []
        # These additional P are fixed under the theta group since y=t^8.
        for terms in ([(0, 1)], support, [(1, y), (3, y)], [(width - 1, y)]):
            outputs = [extract(row, terms) for row in rows]
            ranks.append(check_matrix(outputs, terms))
            matrices += 1
        print(f"D={width:3d} ranks={ranks}")
    check_quotients()
    print(f"{residues} residue pairs, {matrices} matrices, s precision={PRECISION}, "
          f"CPU={process_time() - start:.4f}s")


if __name__ == "__main__":
    main()
