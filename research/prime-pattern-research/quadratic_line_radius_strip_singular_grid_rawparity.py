"""Exact mixed coordinates and Smith factors for the unsigned path series."""

from collections import Counter
from math import isqrt

from quadratic_line_radius_strip_singular_grid_auxiliary import binary_rank, shift_one, smith
from quadratic_line_radius_strip_singular_grid_middlecheck import output, words


def mixed(grid, gap, precision):
    """Remove row and column units, then divide the difference by 2^(gap+4)."""
    scale = 16 << gap
    modulus = scale << precision
    row_inverse = [pow(row[0], -1, modulus) for row in grid]
    col_inverse = [pow(value, -1, modulus) for value in grid[0]]
    result = []
    for i, row in enumerate(grid):
        values = []
        for j, entry in enumerate(row):
            ratio = entry*grid[0][0]*row_inverse[i]*col_inverse[j] % modulus
            assert ratio % scale == 1
            values.append((ratio-1)//scale)
        result.append(values)
    return result


def coordinates(table, precision):
    size = len(table)
    modulus = 1 << precision
    pivot = pow(table[-1][-1], -1, modulus)
    left = [row[-1] for row in table]
    right = [value*pivot % modulus for value in table[-1]]
    assert len({x % size for x in left}) == size
    assert len({y % size for y in right}) == size
    errors = sum((value-left[i]*right[j]) % modulus != 0
                 for i, row in enumerate(table) for j, value in enumerate(row))
    return left, right, errors


def compare(h, bridge):
    gap = len(bridge)
    bits = h+h.bit_length()-1
    width = 1 << bits
    scale = 16 << gap
    modulus = scale*width
    ends = words(h)
    grid = [[output(x+bridge+y) for y in ends] for x in ends]
    table = mixed(grid, gap, bits)
    left, right, errors = coordinates(table, bits)
    assert errors == 0
    misses = 0
    for i, row in enumerate(grid):
        for j, value in enumerate(row):
            phase = pow(1+scale, left[i]*right[j], modulus)
            assert phase*grid[i][0]*grid[0][j] % modulus == value*grid[0][0] % modulus
            misses += phase != (-1)**(gap+1)*value % modulus
    extensions = [coordinates(mixed(grid, gap, bits+t), bits+t)[2] for t in (1, 2, 3)]
    print("Free bits, gap, entries, dropped units, outer-product errors above precision",
          h, gap, len(ends)**2, misses, extensions)
    if h > 5:
        return
    # Work in the mixed cyclic subgroup with parameter u and generator 1+u.
    powers = [shift_one(1 << i, width) for i in range(width)]
    matrix = [[powers[value] for value in row] for row in table]
    expected = [0]
    for i in range(1, len(ends)):
        expected.append(expected[-1]+(i & -i))
    assert smith(matrix, width) == expected
    reduced = [[value % (1 << (width//2)) for value in row] for row in matrix]
    low = smith(reduced, width//2)
    assert low == [value for value in expected if value < width//2]
    assert len(low) < len(ends)
    if h <= 4:
        assert binary_rank(matrix, width) == sum(width-order for order in expected)
    print("Smith rank, largest exponent, lower precision rank", len(expected), expected[-1], len(low))


def sharp_corners(h):
    """Use three reachable ends, varying only the two nearest signs."""
    bits = h+h.bit_length()-1
    gap = bits-4
    bridge = tuple((-1)**i for i in range(gap))
    ends = [(1,)*h, (1,)*(h-1)+(-1,), (1,)*(h-2)+(-1, 1)]
    grid = [[output(x+bridge+y[::-1]) for y in ends] for x in ends]
    scale = 1 << bits
    modulus = 2*scale*scale
    differences = mixed(grid, gap, bits+1)
    phases = []
    for row in differences:
        values = []
        for d in row:
            exponent = (d-scale*(d*(d-1)//2)) % (2*scale)
            assert pow(1+scale, exponent, modulus) == 1+scale*d
            values.append(exponent)
        phases.append(values)
    for table in (differences, phases):
        determinant = table[1][1]*table[2][2]-table[1][2]*table[2][1]
        assert determinant % (2*scale) == scale
    print("Sharp difference and cyclic exponent, h and gap", h, gap)


def divisor_count(n):
    divisors = 1
    p = 3
    while p*p <= n:
        power = 0
        while n % p == 0:
            power += 1
            n //= p
        divisors *= 1+power
        p += 2
    return divisors*(1+(n > 1))


def parity(k, lag):
    height = 1 << (2*k+3)
    limit = isqrt(height-1)
    target = 1+(9 << (k-5))
    step = 1 << (k-lag-1)
    counts = Counter((-1)**(k+1)*output(path) for path in words(k))
    assert all(x % 4 == 1 and x % 3 for x in counts)
    total = Counter()
    for j in range(-((limit+target)//step), (limit-target)//step+1):
        x = target+j*step
        if x % 3 == 0:
            continue
        tau = divisor_count(height-x*x)
        bit = (tau//2) % 2
        assert bit == counts[x] % 2
        total["labels"] += 1
        total["marks"] += bit
        total["impostors"] += bit and tau != 2
    assert total["marks"] % 2 == sum(n for x, n in counts.items() if (x-target) % step == 0) % 2
    print("Unsigned parity", k, lag, dict(total))
    return total["marks"] % 2


if __name__ == "__main__":
    for h in range(1, 7):
        gap = h+h.bit_length()-2
        compare(h, (1,)*gap)
        if gap > 1:
            compare(h, tuple((-1)**i for i in range(gap)))
    for h in range(3, 9):
        sharp_corners(h)
    bits = [parity(k, 2) for k in (7, 10, 13)]
    bits.extend(parity(k, 3) for k in (8, 11, 14))
    assert set(bits) == {0, 1}
