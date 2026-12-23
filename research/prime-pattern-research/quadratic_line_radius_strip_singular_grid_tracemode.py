"""Whole corrected moments, carrying binary group-ring coordinates explicitly."""

from collections import Counter
from fractions import Fraction
from math import isqrt, prod

from flint import fmpz

from quadratic_line_radius_strip_singular_grid_blocktheta import trace_counts


def product(left, right):
    result = 0
    while left:
        bit = left & -left
        left ^= bit
        result ^= right << (bit.bit_length()-1)
    return result


def order(bits):
    return (bits & -bits).bit_length()-1 if bits else float("inf")


def moments(exponent, width):
    value = 1
    for index in range(width.bit_length()-1):
        if exponent & (1 << index):
            value ^= value << (1 << index)
    return value


def coordinates(width):
    entries = {}
    x = 1
    for i in range(width):
        assert x not in entries
        entries[x] = moments(i, width)
        x = x*5 % (4*width)
    return entries


def rows(n, width):
    assert 4*width <= 1 << n
    units = coordinates(width)
    center = 1 << (n+2)
    limit = isqrt(center)
    mul, add, marks, labels = 1, 1, 0, 0
    for x in range(1-4*((limit+1)//4), limit+1, 4):
        label = center-x*x
        labels += 1
        if prod(e+1 for _, e in fmpz(label).factor()) % 4 != 2:
            continue
        mul ^= units[x % (4*width)]
        add ^= moments((x-1)//4 % width, width)
        marks += 1
    if n in (9, 11):
        check = 1
        for x, count in trace_counts(n, Counter()).items():
            if count % 2:
                check ^= units[x % (4*width)]
        assert mul == check
    assert order(mul) == order(add) == n
    print("Height, positions, marks, early bits", n, labels, marks, hex((mul >> n) & 0xffffffff))
    return mul, add


def scan(lo, hi, width):
    data = {n: rows(n, width) for n in range(lo, hi+1, 2)}
    for n in range(lo, hi-3, 2):
        orders = []
        for i in range(2):
            delta = product(data[n][i], data[n+4][i]) ^ product(data[n+2][i], data[n+2][i])
            orders.append(order(delta & ((1 << width)-1)))
        assert orders[0] == 3*n+4
        print("Heights starting at, multiplicative and additive orders", n, orders)
    return data


def smith(matrix, width):
    """Eliminate over F2[z] modulo z^width, keeping only pivot orders."""
    matrix = [row[:] for row in matrix]
    pivots = []
    mask = (1 << width)-1
    while matrix:
        size = len(matrix)
        cost, i, j = min((order(matrix[i][j]), i, j)
                         for i in range(size) for j in range(size))
        if cost >= width:
            break
        pivots.append(cost)
        pivot = matrix.pop(i)
        for row in matrix:
            while row[j]:
                shift = order(row[j])-cost
                assert shift >= 0
                for k in range(size):
                    row[k] ^= (pivot[k] << shift) & mask
            row.pop(j)
    return pivots


def artin_hasse(size):
    """Rational exponential coefficients via their logarithmic derivative."""
    coeff = [Fraction(1)]
    for i in range(1, 2*size):
        value = sum(coeff[i-(1 << j)] for j in range(i.bit_length()))/i
        assert value.denominator % 2
        coeff.append(value)
    binary = [int(x.numerator % 2) for x in coeff]
    matrix = [[binary[2*i-j] if 2*i >= j else 0 for j in range(1, size+1)]
              for i in range(1, size+1)]
    # Success in the given order without row swaps checks every leading minor.
    for index, pivot in enumerate(matrix):
        assert pivot[index] == 1
        for j in range(index+1, size):
            if matrix[j][index]:
                matrix[j] = [a ^ b for a, b in zip(matrix[j], pivot)]
    print("Universal leading minors", size)


def hankel(data, width):
    counts = Counter()
    for n in sorted(data):
        size = (max(data)-n)//4+1
        for length in range(1, size+1):
            matrix = [[data[n+2*i+2*j][0] for j in range(length)] for i in range(length)]
            expected = [j*(n+2*j-2) for j in range(1, length+1)]
            assert expected[-1] < width
            assert smith(matrix, width) == expected
            limit = expected[-1]
            truncated = [[x % (1 << limit) for x in row] for row in matrix]
            assert smith(truncated, limit) == expected[:-1]
            counts["pivots"] += length
            counts["truncations"] += 1
            counts["beyond determinant"] += sum(expected) >= width
    print("Window, width and checks", min(data), max(data), width, dict(counts))


if __name__ == "__main__":
    artin_hasse(64)
    data = scan(11, 29, 512)
    hankel({n: row for n, row in data.items() if n >= 21}, 512)
    data[9] = rows(9, 128)
    small = {n: tuple(x % (1 << 128) for x in row) for n, row in data.items()}
    hankel(small, 128)
