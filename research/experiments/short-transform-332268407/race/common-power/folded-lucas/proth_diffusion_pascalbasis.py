"""Trace products, folded dyadic sums and their boundary at odd square exponents."""

from math import prod
from time import process_time

from flint import ctx, fmpz

from grid_parallel_pelldisketa import multiply
from grid_parallel_pelldisklowlog import next_multiplier
from grid_parallel_pelldisklowrank import gray
from proth_diffusion_pascalarc import HEIGHT, LEVELS, odd_rows
from proth_diffusion_slope import direct


def products(generators, width):
    table = [1]
    for generator in generators:
        table += [multiply(entry, generator, width) for entry in table]
    return table


def tower(height, width):
    native = []
    strip = None
    b, h = [], []
    for _ in range(height):
        step, strip = next_multiplier(native, strip, width)
        native.append(step)
        b.append(sum(int(c) << j for j, c in enumerate(step.coeffs())))
        h.append(sum(int(c) << j for j, c in enumerate(strip.coeffs())))
    return b, h


def shift(i):
    return (i - gray(i).bit_count()) // 2


def coordinates(rows):
    """Pack every Laurent polynomial after shifting the common origin by P/2."""
    size = len(rows)
    result = []
    for d in range(size):
        value = 0
        for i in range(d + 1):
            if (gray(i) ^ gray(d)) & i == 0:
                value ^= rows[gray(i)] << (size // 2 - shift(i))
        result.append(value)
    return result


def joined(width, basis, products_d, transformed):
    """Compare the contraction with all original terms in each dyadic interval."""
    combined = 0
    for d, term in enumerate(transformed):
        combined ^= multiply(term, products_d[gray(d)], width)
    return multiply(combined, basis, width) & ((1 << width) - 1)


def verification():
    tests = blocks = reads = shared = earlier = 0
    for height in range(2, 9):
        size = 1 << height
        width = 3 * size
        b, log = tower(height, width)
        basis = products(b, width)
        products_d = products([multiply(x, x, width + 1) >> 1 for x in b], width)
        zero = 1
        for x in log:
            zero = multiply(zero, 1 ^ x, width)
        for d in range(size):
            td = 1
            for j in range(height):
                td = multiply(td, log[j] ^ (1 - (gray(d) >> j & 1)), width)
            assert td == multiply(products_d[gray(d)], zero, width)
            literal = 0
            for i in range(d, size):
                if (gray(i) ^ gray(d)) & ~i == 0:
                    literal ^= basis[gray(i)] << shift(i)
            assert td == literal % (1 << width)
            tests += 1
        for levels in range(1, height // 2 + 1):
            rows = odd_rows(height, levels)
            transformed = coordinates(rows)
            total = 0
            for m, polynomial in enumerate(rows):
                total ^= multiply(polynomial << (size // 2), basis[m], width)
            assert total == joined(width, zero, products_d, transformed)
            for j in range(height):
                a = 1 << j
                factor = b[j] << (a - 1)
                values = [transformed[d] ^ transformed[2 * a - 1 - d] for d in range(a)]
                folded = joined(width, factor, products_d, values)
                ordinary = 0
                for i in range(a, 2 * a):
                    ordinary ^= multiply(
                        rows[gray(i)] << (size // 2), basis[gray(i)], width
                    )
                assert ordinary == folded
                blocks += 1
                if 2 * a * (2 * a + 1) <= 2 * size:
                    boundary = [x & (1 << (size // 2)) for x in values]
                    estimated = joined(width, factor, products_d, boundary)
                    if estimated != folded:
                        shared += 1
                    if folded and (
                        not estimated or (folded & -folded) < (estimated & -estimated)
                    ):
                        earlier += 1
            for j in range(size):
                q, residue = divmod(j * (j + 1) // 2, size)
                if residue > size - 1 - j:
                    continue
                points = direct(1 + 8 * residue)
                true = sum(y % (4 << levels) != 0 for _, y in points) % 2
                assert (transformed[j] >> (size // 2 - q)) & 1 == true
                reads += 1
    print(
        "Trace basis comparisons, folded blocks, direct leading readings",
        tests,
        blocks,
        reads,
    )
    print("Boundary differs from full block, earlier full leader", shared, earlier)


def boundary_controls():
    """Use actual row constants, then independently use positive square pairs."""
    compared = 0
    for height in range(4, 14):
        size = 1 << height
        for levels in (1, height // 2):
            rows = odd_rows(height, levels)
            expected = []
            for i in range(size):
                if (i + 1) * (i + 2) > 2 * size:
                    break
                pairs = direct((2 * i + 1) ** 2)
                expected.append(sum(y % (4 << levels) != 0 for _, y in pairs) % 2)
                bit = 0
                for j, mark in enumerate(expected):
                    if (gray(i) ^ gray(j)) & ~i == 0:
                        bit ^= mark
                assert bit == (rows[gray(i)] >> shift(i)) & 1
                compared += 1
    print("Actual boundary bits", compared)


def single_level():
    """Compare the lowest term of a whole boundary block with its folded form."""
    orders = []
    for a in range(5):
        j = 2 * a + 1
        size = 1 << j
        width = 4 * size + 2
        b, _ = tower(j + 1, width)
        basis = products(b, width)
        squares = []
        for i in range(2 * size):
            points = direct((2 * i + 1) ** 2)
            if sum((y & -y) == 4 << a for _, y in points) % 2:
                squares.append(i)
        assert squares == [size + 2 * n * (n + 1) for n in range(1 << a)]
        value = 0
        for i in range(size, 2 * size):
            for d in squares:
                if d <= i and (gray(d) ^ gray(i)) & ~i == 0:
                    value ^= basis[gray(i)] << shift(i)
        order = (value & -value).bit_length() - 1
        assert order == 2 * size + (2 << a) - 2
        orders.append(order)
    print("Single-level boundary orders", orders)


def prize():
    a = LEVELS - 1
    size = 1 << (2 * a + 1)
    assert 2 * (2 * a + 2) + 1 <= HEIGHT
    first = 2 * size - 1
    single = first + (2 << a) - 1
    identity = (7, 32377, 524287, 1212847)
    assert all(fmpz(p).is_prime() for p in identity)
    assert prod(identity) == 4 * size - 1 < 1 << (2 * LEVELS + 2)
    assert sum(p % 4 == 1 for p in identity) == 1
    print(
        "Prize block length, full order, top injection boundary order",
        size,
        first,
        single,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for this replay")
    ctx.threads = 1
    start = process_time()
    verification()
    boundary_controls()
    single_level()
    prize()
    print("Python CPU", process_time() - start)
