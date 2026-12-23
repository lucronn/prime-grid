"""Check the entire quintic transfer and the single column left after parity filtering."""

from math import isqrt

from flint import ctx, nmod_poly

from grid_parallel_pelldisketa import inverse_unit, theta
from grid_parallel_pelldiskfold import direct_count
from grid_parallel_pelldiskjump import kernels, left_rows, positions, roots


def polynomial(bits, count):
    return nmod_poly([(bits >> i) & 1 for i in range(count)], 2)


def substitute(poly, image, length):
    return poly.compose_mod(image, nmod_poly([0, 1], 2) ** length)


def stride(poly, size, first, count):
    return nmod_poly([int(poly[first + size * j]) for j in range(count)], 2)


def product(matrix, column, length):
    return [
        sum((a.mul_low(b, length) for a, b in zip(row, column, strict=True)), nmod_poly([], 2))
        for row in matrix
    ]


def coordinates(size, count):
    n = size * count
    assert n <= 8192
    u = polynomial(theta(), n)
    psi = nmod_poly([], 2)
    for j in range(isqrt(2 * n) + 1):
        psi[j * (j + 1) // 2] = 1
    a = u.mul_low((1 + u).inverse_series_trunc(n), n)
    weight = (psi**2).mul_low((1 + u**3).inverse_series_trunc(n), n)
    columns = []
    for _ in range(size):
        columns.append([stride(weight, size, k, count) for k in range(size)])
        weight = weight.mul_low(a, n)
    return list(zip(*columns, strict=True))


def all_paths(size, count, depth):
    """Check D(z) times the root product against the permutation and D(z^s)."""
    z = nmod_poly([0, 1], 2)
    s = 5**depth
    basis = coordinates(size, count)
    matrix = kernels(size)
    values, jacobian, _ = roots(depth, count)
    u = polynomial(theta(), count)
    # The first quintic uses u instead of u/(1+u), adding the extra 1+u.
    factor = substitute(polynomial(jacobian, count), u, count)
    inverse = (1 + u).mul_low(factor.inverse_series_trunc(count), count)
    current = basis
    for value in values:
        root = substitute(polynomial(value, count), u, count)
        powers = [root.pow_trunc(i, count) for i in range(9)]
        next_rows = [[nmod_poly([], 2) for _ in range(size)] for _ in range(size)]
        for d, terms in enumerate(matrix):
            for i, row in enumerate(terms):
                for k in positions(row):
                    for j in range(size):
                        next_rows[j][k] += current[j][i].mul_low(powers[d], count)
        current = next_rows
    ones = 0
    for i, row in enumerate(basis):
        shift, target = divmod(i * s + (s - 1) // 4, size)
        for j, item in enumerate(row):
            expected = (substitute(item, z**s, count) * z**shift).truncate(count)
            assert current[target][j].mul_low(inverse, count) == expected
            ones += sum(int(x) for x in expected.coeffs())
    assert ones
    print("Size, depth, checked coefficients, ones", size, depth, size**2 * count, ones)


def solve_column(basis, column, count):
    """Solve over binary series with unit pivots, using the triangular constant matrix."""
    size = len(basis)
    rhs = [nmod_poly([int(i == column)], 2) for i in range(size)]
    rows = [[*a, b] for a, b in zip(basis, rhs, strict=True)]
    for i, row in enumerate(rows):
        assert row[i][0] == 1
        inverse = row[i].inverse_series_trunc(count)
        row[:] = [x.mul_low(inverse, count) for x in row]
        for j, other in enumerate(rows):
            if j == i:
                continue
            factor = other[i]
            for k in range(i, size + 1):
                other[k] += factor.mul_low(row[k], count)
    result = [row[-1] for row in rows]
    assert product(basis, result, count) == rhs
    return result


def endpoint_marks(step, shift, count, h):
    size = h // 4
    low = step + shift
    a = pow(15, -1, 2 * size)
    column = ((-low * pow(15, -1, h)) % h - 1) // 4
    assert column % 2 == 0
    k = (low - 17) // 15
    first, rem = divmod(k + 4 * column + 2 + 2 * a, h)
    assert rem == 0 and first > 0
    length = 1 << (first - 1 + step // h * (count - 1)).bit_length()
    matrix = coordinates(size, length)
    solved = solve_column(matrix, column, length)
    # Express the left row in z, independently of the quintic roots.
    u = polynomial(theta(), length)
    rows = list(left_rows(size, length))
    left = [substitute(nmod_poly([r >> j & 1 for r in rows], 2), u, length) for j in range(size)]
    entry = product([left], solved, length)[0]
    value = entry.mul_low((1 + u).inverse_series_trunc(length), length)
    unit = polynomial(inverse_unit(theta(), length), length)
    z_of_u = (nmod_poly([0, 1], 2) * unit.inverse_series_trunc(length)).truncate(length)
    exponent, rem = divmod(low + 15 * (4 * column + 1), h)
    assert rem == 0
    scale = unit.pow_trunc(exponent * pow(15, -1, length) % length, length)
    full = substitute(value, z_of_u, length).mul_low(scale, length)
    samples = stride(full, step // h, first - 1, count)
    marks = substitute(samples, u, count).mul_low(1 + u**3, count)
    if step == h:
        assert 60 * column == step - shift - 15 and exponent == 2 and first == 1
    return marks, column


def collapsed(step, shift, count, h):
    marks, column = endpoint_marks(step, shift, count, h)
    for t in range(count):
        assert marks[t] == direct_count(shift + step * (1 + 15 * t)) % 2
    print("Step, shift, block, column, checked", step, shift, h, column, count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for this replay")
    ctx.threads = 1
    for size in (2, 4, 8, 16):
        for depth in (1, 2, 4):
            all_paths(size, 256, depth)
    for h in (8, 16, 32, 64, 128, 256):
        for shift in (1, 241):
            collapsed(256, shift, 64, h)
    for h in (8, 16):
        collapsed(16, 1, 128, h)
