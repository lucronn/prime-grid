"""Mixed odd and dyadic periods of the binary sphere walk."""

import resource
from collections import Counter
from math import lcm

from flint import ctx, fmpz

from grid_knownresidual import exponents


def orbit(q):
    """Columns for the two moves after dividing the point by 2 at each step."""
    half = (q + 1) // 2
    points = [(2, -3 % q, 1)]
    indices = {points[0]: 0}
    columns = []
    for x, y, z in points:
        column = 0
        for sign in (-1, 1):
            point = (y, (3 * z + sign * x) * half % q, (sign * x - z) * half % q)
            if point not in indices:
                indices[point] = len(points)
                points.append(point)
            column ^= 1 << indices[point]
        columns.append(column)
    return points, columns


def positions(bits):
    while bits:
        low = bits & -bits
        yield low.bit_length() - 1
        bits ^= low


def apply(matrix, column):
    result = 0
    for i in positions(column):
        result ^= matrix[i]
    return result


def compose(left, right):
    return [apply(left, col) for col in right]


def odd_check(q, order, period):
    points, matrix = orbit(q)
    assert len(points) == (108 if q == 9 else 972)
    assert len({pow(2, i, q) for i in range(order)}) == order
    assert pow(2, order, q) == 1
    fourth = compose(matrix, matrix)
    fourth = compose(fourth, fourth)
    assert period + 4 in (8, 32)
    power, exponent = fourth, 4
    while exponent < period + 4:
        power = compose(power, power)
        exponent *= 2
    assert exponent == period + 4 and power == fourth

    cycle = lcm(order, period)
    rows = []
    column = 1
    for step in range(4 + cycle):
        scale = pow(2, step, q)
        row = 0
        for i in positions(column):
            x, y, _ = points[i]
            for sign in (-1, 1):
                residue = ((sign * x - y) * scale - 1) * pow(4, -1, q) % q
                row ^= 1 << residue
        shifted = ((row << (q // 3)) & ((1 << q) - 1)) | (row >> (2 * q // 3))
        assert row != shifted
        rows.append(row)
        column = apply(matrix, column)
    assert column == fourth[0]
    print(
        "Modulus, states, cycle, support sizes",
        q,
        len(points),
        cycle,
        sorted(Counter(x.bit_count() for x in rows).items()),
    )
    return rows


def binary_gcd(left, right):
    while right:
        while left.bit_length() >= right.bit_length():
            left ^= right << (left.bit_length() - right.bit_length())
        left, right = right, left
    return left


def expected_rank(k, q, m):
    ordinary = max(m - k + 1, 0)
    cubic = max(m - k + 1 + (k // 2 % 2), 0)
    return ordinary + 2 * cubic + (q - 3) * m


def rank_controls():
    points = [(2, -3, 1)]
    checks = 0
    for k in range(2, 16):
        signed = [((s * x - y) - 1) // 4 for x, y, _ in points for s in (-1, 1)]
        for q in (3, 9, 27):
            for m in (1, 2, 4, 8, 16, 32):
                length = q * m
                poly = 0
                for v in signed:
                    poly ^= 1 << (v % length)
                common = binary_gcd(poly, (1 << length) | 1)
                rank = length + 1 - common.bit_length()
                assert rank == expected_rank(k, q, m)
                checks += 1
        points = [
            (2 * y, 3 * z + s * x, s * x - z) for x, y, z in points for s in (-1, 1)
        ]
    print("Mixed cyclic ranks", checks)


def mixed_check(q, m, period):
    """Independent finite walk directly on the exponents of A, B and C."""
    size = q * m
    support = {(0, size - 1, 0)}
    previous = []
    for n in range(4 * m + 2 * period):
        following = set()
        row = 0
        for a, b, c in support:
            row ^= (1 << ((2 * a - b) % size)) ^ (1 << ((-2 * a - b - 1) % size))
            plus = (b, (2 * a + 3 * c + 1) % size, (2 * a - c) % size)
            minus = (b, (-2 * a + 3 * c) % size, (-2 * a - c - 1) % size)
            following.symmetric_difference_update((plus, minus))
        support = following
        if n >= 4 * m:
            previous.append(row)
    assert previous[:period] == previous[period:]
    print("Mixed modulus, repeated rows", size, period)


def row_index(p):
    return 4 + (p // 2 - 6) % 252


def collisions(rows):
    known = exponents()
    width = 2**17
    for prime, composite, factor in (
        (37_156_667, 367_458_107, 9_553_910_783),
        (77_232_917, 407_534_357, 64_390_428_407),
    ):
        assert prime in known and bool(fmpz(composite).is_prime())
        assert prime >= 8 * width + 5
        assert composite - prime == 2 * 5 * 252 * width
        assert bool(fmpz(factor).is_prime()) and factor % 3 == 2
        assert (pow(2, composite, factor * factor) - 1) % factor == 0
        assert pow(2, composite, factor * factor) != 1
        index = row_index(prime)
        assert index == row_index(composite)
        print(
            "Exponents, factor, mod-27 row", prime, composite, factor, hex(rows[index])
        )
    old = tuple(rows[row_index(p)] for p in (521, 1033))
    assert old[0] != old[1]
    print("Previous collision at mod 27", *(hex(row) for row in old))
    for p in (332_192_831, 334_424_399):
        print("Prize exponent and mod-27 row", p, hex(rows[row_index(p)]))


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (5, 6))
    ctx.threads = 1
    odd_check(9, 6, 4)
    full = odd_check(27, 18, 28)
    rank_controls()
    mixed_check(9, 2, 24)
    mixed_check(9, 4, 48)
    collisions(full)
