"""Grouped binary sections of the disk equations and the uniform 5-section jump."""

from tempfile import TemporaryDirectory

from flint import ctx, fmpz

from grid_parallel_pelldisk import SHIFT, M
from grid_parallel_pelldisketa import multiply, power, theta
from grid_parallel_pelldiskfold import direct_count
from grid_parallel_pelldiskseries import tail
from grid_scalar_double import compile_native

DEPTH = 143_067_654
A = 0b10011  # 1 + y + y^4
B = 0b110010  # y + y^4 + y^5
C = 0b111  # 1 + y + y^2


def positions(value):
    while value:
        lowest = value & -value
        yield lowest.bit_length() - 1
        value ^= lowest


def fraction_power(unit, numerator, denominator, width):
    assert width & (width - 1) == 0
    exponent = numerator * pow(denominator, -1, width) % width
    return power(unit, exponent, width)


def compose(poly, series, width):
    value = 0
    for j in reversed(range(poly.bit_length())):
        value = multiply(value, series, width) ^ ((poly >> j) & 1)
    return value


def section(poly, start, step, count):
    return sum(((poly >> (start + step * i)) & 1) << i for i in range(count))


def kernels(size):
    """N_d on the reduced carries, with row i and column j."""
    width = 5 * size + 6
    weights = power(C, 3, width)
    rows = [[] for _ in range(9)]
    for i in range(size):
        product = multiply(power(A, i, width), power(B, size - 1 - i, width), width)
        product = multiply(weights, product, width)
        for d in range(9):
            end = size * (d + 1) - 2
            count = min(size, 1 + end // 5)
            rows[d].append(section(product, end, -5, count))
    return rows


def left_rows(size, count):
    """Successive u output rows after the initial coefficient extraction."""
    width = 2 * size
    shift = pow(15, -1, width)
    precision = width * count
    # Frobenius makes each active bit of the prefactor a two- or three-term product.
    prefactor = 1
    for j in positions(49 * pow(15, -1, precision) % precision):
        prefactor ^= prefactor << (1 << j)
    for j in positions(7 * pow(3, -1, precision) % precision):
        prefactor ^= (prefactor << (1 << j)) ^ (prefactor << (2 << j))
    for t in range(count):
        row = 0
        basis = 1
        index = width * (t + 1) - 1 - shift
        for j in range(min(width, index + 1)):
            if (prefactor >> (index - j)) & 1:
                row ^= basis
            basis ^= basis << 1
        yield section(row ^ (row >> 1), 0, 2, size)


def terminal_series(p, correction, width):
    """Coefficients feeding the last site, after pairing adjacent odd carries."""
    unit = fraction_power(3, -(p + 3) // 4, 1, width)
    image = multiply(2, fraction_power(3, -1, 1, width), width)
    value = compose(correction, power(image, 2, width), width)
    return (multiply(unit, value, width) << (p // 4)) & ((1 << width) - 1)


def vector_times(vector, matrix):
    result = 0
    for i in positions(vector):
        result ^= matrix[i]
    return result


def transpose(matrix):
    result = [0] * len(matrix)
    for i, row in enumerate(matrix):
        for j in positions(row):
            result[j] |= 1 << i
    return result


def reach(initial, matrices):
    """Take spans at each fixed word length. The old basis is not retained."""
    basis = [initial]
    ranks = []
    size = len(matrices[0])
    for _ in range(6):
        pivots = {}
        for row in basis:
            for matrix in matrices:
                out = vector_times(row, matrix)
                while out:
                    pivot = out.bit_length()
                    if pivot not in pivots:
                        pivots[pivot] = out
                        break
                    out ^= pivots[pivot]
            if len(pivots) == size:
                return ranks + [size]
        ranks.append(len(pivots))
        basis = list(pivots.values())
    raise ArithmeticError(f"Observed ranks {ranks} below dimension {size}")


def powers(matrix):
    """Repeated squaring over the binary field up to the first identity."""
    order = 1
    identity = [1 << i for i in range(len(matrix))]
    result = []
    while matrix != identity:
        assert order < len(matrix)
        result.append(matrix)
        matrix = [vector_times(row, matrix) for row in matrix]
        order *= 2
    return order, result


def period_bound(size):
    """Nicolas–Serre bound on T_5 for the two level-one polynomials."""
    degree = (2 * size + 4) // 6
    m = degree.bit_length() - 1
    g = (1 << (m // 2)) + (1 << ((m + 1) // 2)) - 1
    return min(size, 1 << (4 * g + 3).bit_length())


def check_hecke(matrix):
    """Apply U_5 to q-series, independently of the carry polynomials."""
    width = 8192
    u = theta()
    x = u ^ power(u, 4, width)
    high = power(x, 3, width)
    step = power(1 ^ u, 4, width)
    count = (width + 4) // 5
    mask = (1 << count) - 1
    basis = []
    expected = []
    pascal = [0] * len(matrix)
    column = 1
    for i in range(len(matrix)):
        for j in positions(column):
            pascal[j] |= 1 << i
        column ^= column << 1
        basis.append(high & mask)
        expected.append(section(high, 0, 5, count))
        high = multiply(high, step, width)
    for i, row in enumerate(pascal):
        action = vector_times(vector_times(row, matrix), pascal)
        assert action >> i == 1
        assert vector_times(action, basis) == expected[i]
    print("U_5 comparison, rows and checked coefficients per row", len(matrix), count)


def check_word(size, correction):
    matrices = kernels(size)
    transposes = [transpose(matrix) for matrix in matrices]
    left = next(left_rows(size, 1))
    h = 4 * size
    p = -pow(15 * pow(5, DEPTH, h), -1, h) % h
    end = terminal_series(p, correction, size)
    right = vector_times(end, transposes[4])
    left_ranks = reach(left, matrices)
    right_ranks = reach(right, transposes)
    if size == 128:
        check_hecke(matrices[4])
    period, squares = powers(matrices[4])
    assert period_bound(size) % period == 0
    row = left
    for j in positions((DEPTH - 2) % period):
        row = vector_times(row, squares[j])
    bit = (row & right).bit_count() % 2
    print("Block, order, bit, left and right ranks", h, period, bit, left_ranks, right_ranks)


def roots(depth, width):
    """Substitute the simple zero branch and accumulate its triangular Jacobian."""
    value = 2
    result = []
    jacobian = 1
    for j in range(depth):
        current = 0
        for _ in range(width.bit_length() + 1):
            fourth = power(current, 4, width)
            fifth = multiply(fourth, current, width)
            factor = 1 ^ fifth if j == 0 else 1 ^ current ^ fourth
            updated = multiply(value, factor, width) ^ fourth ^ fifth
            slope = 1 ^ fourth ^ (multiply(value, fourth, width) if j == 0 else value)
            if updated == current:
                break
            # Newton step in F_2. The derivative has constant term one.
            current ^= multiply(updated ^ current, power(slope, width - 1, width), width)
        else:
            raise ArithmeticError("Quintic substitution did not stabilize")
        jacobian = multiply(jacobian, slope, width)
        result.append(current)
        value = fifth
    last = multiply(value, power(1 ^ value, width - 1, width), width)
    return result, jacobian, last


def apply_site(matrices, root, vector, width, central):
    """Contract from the right in the truncated series ring."""
    output = [0] * len(vector)
    for d, matrix in enumerate(matrices):
        if central and d != 4:
            continue
        monomial = power(root, d, width)
        if not monomial:
            continue
        for i, row in enumerate(matrix):
            weighted = 0
            for j in positions(row):
                weighted ^= vector[j]
            output[i] ^= multiply(monomial, weighted, width)
    return output


def grouped(step, shift, count, depth, h, correction):
    """All requested coefficients after one block of log2(h) Cartier sections."""
    size = h // 4
    matrices = kernels(size)
    s = 5**depth
    a = pow(15, -1, 2 * size)
    p = (-(step + shift) * pow(15 * s, -1, h)) % h
    assert p % 4 == 1
    k = (step + shift - 17) // 15
    offset, rem = divmod(k + s * p + 1 + 2 * a, h)
    assert rem == 0 and step % h == 0
    needed = offset + step // h * (count - 1)
    width = 1 << (needed - 1).bit_length()
    precision = 1 << (width + s - 1).bit_length()
    values, jacobian, last = roots(depth, precision)
    assert last & ((1 << (s + 1)) - 1) == 1 << s
    numerator = -(step + shift) - p * 15 * s
    assert numerator % h == 0
    scale = fraction_power(last >> s, numerator // h, 15 * s, width)
    scale = multiply(scale, power(jacobian, width - 1, width), width)

    # Each block of L additional terminal powers supplies a common y_last^5.
    blocks = 1 + (needed - 1) // s
    terminal = terminal_series(p, correction, size << (blocks - 1).bit_length())
    vector = [0] * size
    for b in range(blocks):
        monomial = power(values[-1], 5 * b, width)
        for j in range(size):
            if (terminal >> (b * size + j)) & 1:
                vector[j] ^= monomial
    left = [0] * size
    for t, row in enumerate(left_rows(size, width)):
        for j in positions(row):
            left[j] |= 1 << t

    full = partial = vector
    for j in reversed(range(depth)):
        full = apply_site(matrices, values[j], full, width, False)
        # Retain the exact edges, but restrict all interior powers to four.
        partial = apply_site(matrices, values[j], partial, width, 0 < j < depth - 1)

    def extract(result):
        total = 0
        for weight, term in zip(left, result, strict=True):
            total ^= multiply(weight, term, width)
        return section(multiply(scale, total, width), offset - 1, step // h, count)

    return extract(full), extract(partial)


def controls(exe):
    paired = []
    for step, shift, count in ((16, 1, 128), (256, 1, 64), (256, 241, 64)):
        circles = [direct_count(shift + step * (1 + 15 * i)) % 2 for i in range(count)]
        marks = sum(bit << i for i, bit in enumerate(circles))
        primes = sum(int(fmpz(shift + step * (1 + 15 * j)).is_prime()) << j for j in range(count))
        assert primes & ~marks == 0
        last = (step + shift - 17) // 15 + step * (count - 1)
        for depth in (2, 4):
            _, data = tail(exe, depth, step + shift, 1 + last // (8 * 5**depth))
            if step == 256 and depth == 4:
                paired.append((data, marks, primes))
            for h in (8, 16) if step == 16 else (16, 32, 64):
                exact, center = grouped(
                    step, shift, count, depth, h, int.from_bytes(data, "little")
                )
                lam = theta() & ((1 << count) - 1)
                jacobian = 1 ^ power(lam, 3, count)
                full = multiply(jacobian, compose(exact, lam, count), count)
                partial = multiply(jacobian, compose(center, lam, count), count)
                assert full == marks
                if depth == 2:
                    assert partial == full
                else:
                    errors = (partial ^ full).bit_count()
                    missed = (primes & ~partial).bit_count()
                    print(
                        "Uniform errors and missed primes",
                        step,
                        shift,
                        h,
                        errors,
                        count,
                        missed,
                        primes.bit_count(),
                    )
                    assert errors and missed
    (one, marks_a, primes_a), (two, marks_b, primes_b) = paired
    assert one == two == bytes([7])
    assert (marks_a ^ marks_b).bit_count() == 32 and (primes_a ^ primes_b).bit_count() == 31
    print("Same four correction bits, differing marks and prime flags", one.hex(), 32, 31)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to check the transfer")
    ctx.threads = 1
    assert SHIFT > 11 and M >= SHIFT and DEPTH % 2 == 0
    assert period_bound(1 << 24) == 16384 and (DEPTH - 2) % 16384 == 2564
    with TemporaryDirectory() as tmp:
        exe = compile_native(tmp, "grid_parallel_pelldiskseries")
        controls(exe)
        _, data = tail(exe, DEPTH, 1, 256)
        for bits in range(10):
            check_word(1 << bits, int.from_bytes(data, "little"))
