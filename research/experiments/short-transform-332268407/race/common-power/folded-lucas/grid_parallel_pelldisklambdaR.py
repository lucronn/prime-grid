"""Compute the binary Lambert logarithmic derivative using the linear degree bound."""

from math import isqrt
from time import process_time

import gmpy2 as gmp
from flint import ctx

import grid_parallel_pelldisklambert as reference


def family(size):
    """The q rows of F, each packed as a polynomial in X."""
    modulus = 4 * size
    mask = (1 << size) - 1
    weights = [0] * modulus
    residue = unit = 1
    constant = 0
    for _ in range(size):
        weights[residue] = weights[-residue] = unit << 1 & mask
        quotient, residue = divmod(-3 * residue, modulus)
        unit = (unit ^ unit << 1) & mask
        if quotient % 2:
            constant ^= unit
    assert constant % 2 and residue == unit == 1
    rows = [constant] + [0] * (size // 2 - 1)
    for d in range(1, len(rows), 2):
        for n in range(d, len(rows), d):
            rows[n] ^= weights[d % modulus]
    return rows


def encode(rows, width, stride, scale=1):
    """Expand a byte at a time. Scale two substitutes X² and q² simultaneously."""
    table = [0]
    for bit in range(8):
        table += [item | (1 << (scale * width * bit)) for item in table]
    packed = []
    for row in rows:
        value = 0
        for offset in range(0, row.bit_length(), 8):
            value |= table[(row >> offset) & 255] << (offset * scale * width)
        packed.append(gmp.mpz(value))
    return gmp.pack(packed, stride * scale)


def multiply(rows, other, square_other=False):
    """Exact Kronecker product modulo X^size and q^(size/2) over F₂."""
    count = len(rows)
    size = 2 * count
    width = 2 * (size.bit_length() - 1)
    stride = 2 * size * width
    # Each product coefficient counts at most size*count < 2^width terms.
    mask = ((gmp.mpz(1) << (size * width)) - 1) // ((1 << width) - 1)
    for j in range(count.bit_length() - 1):
        mask |= mask << (stride << j)
    left = encode(rows, width, stride)
    right = encode(other, width, stride, 2 if square_other else 1)
    packed = gmp.unpack((left * right) & mask, stride)
    result = [sum(1 << j for j in range(size) if row.bit_test(j * width)) for row in packed]
    return result + [0] * (count - len(result))


def inverse(rows):
    """1/F(X,q) = F(X,q) / F(X²,q²) in characteristic two."""
    count = len(rows)
    if count == 1:
        assert rows[0] & 1
        return [rows[0] & 3]
    mask = (1 << count) - 1
    half = [row & mask for row in rows[: count // 2]]
    return multiply(rows, inverse(half), square_other=True)


def delta_rows(data):
    """Map q coefficients to Δ coefficients by binary sections, keeping X packed."""
    count = len(data)
    # Δ=q ψ(q)^8. Each odd branch divides by ψ(q)^4 after halving.
    offsets = [2 * j * (j + 1) for j in range(1, isqrt(count) + 1) if 2 * j * (j + 1) < count]

    def convert(rows):
        if len(rows) == 1:
            return rows
        odd = rows[1::2]
        for i in range(len(odd)):
            for step in offsets:
                if step > i:
                    break
                odd[i] ^= odd[i - step]
        out = [0] * len(rows)
        out[::2] = convert(rows[::2])
        out[1::2] = convert(odd)
        return out

    return convert(data)


def generate(size):
    """Return [Δ^k]R for k=0,...,size/2 at precision X^size."""
    assert size >= 4 and size & (size - 1) == 0
    rows = family(size)
    odd = [row if j % 2 else 0 for j, row in enumerate(rows)]
    quotient = multiply(odd, inverse(rows))
    return delta_rows(quotient) + [1 << (size // 2)]


def boundary(k):
    """Proved coefficient of X^(2k), and degree support above it."""
    return int(k.bit_count() <= 2)


def candidate_order(k):
    """Empirical order, tested separately from the proved support bound."""
    if k % 2 == 0:
        return 2 * candidate_order(k // 2)
    if k == 1:
        return 1
    total = 2 * k
    for _ in range(2):
        k ^= 1 << (k.bit_length() - 1)
        if k == 1:
            break
        total += 2 * k
    return total


def check_bounds(columns):
    size = 2 * (len(columns) - 1)
    assert columns[0] == 0
    for k, column in enumerate(columns[1:], 1):
        leading = (column & -column).bit_length() - 1 if column else size
        diagonal = (1 << k) if k & (k - 1) == 0 else 0
        assert column & ((1 << (2 * k)) - 1) == diagonal
        if 2 * k < size:
            assert (column >> (2 * k)) & 1 == boundary(k)
        if k % 2 == 0:
            half = columns[k // 2]
            squared = sum(1 << (2 * i) for i in range(size // 2) if half >> i & 1)
            assert squared == column
        assert leading == min(size, candidate_order(k)), (k, leading)


def check_at_double_precision(columns):
    """Recompose Δ from odd squares, then test θF = F R at eight extra z exponents."""
    size = 2 * (len(columns) - 1)
    points = [size - 1 - j * (size // 16 + 1) for j in range(8)]
    squares = [n * n for n in range(1, isqrt(size - 1) + 1, 2)]
    mask = (1 << size) - 1
    power = 1
    q = [0] * size
    for row in columns[1:]:
        full = 0
        for square in squares:
            full ^= power << square
        power = full & mask
        active = power
        while active:
            bit = active & -active
            q[bit.bit_length() - 1] ^= row
            active ^= bit

    # Rebuild the signed lifts using both terms in each integral summand.
    modulus = 4 * size
    constant = 0
    signed = [0] * size
    weight = 1
    for j in range(size):
        value = pow(-3, j, modulus)
        previous = pow(-3, (j - 1) % size, modulus)
        assert (3 * previous + value) % modulus == 0
        if (3 * previous + value) // modulus % 2:
            constant ^= weight
        d = min(value, modulus - value)
        if d < size:
            signed[d] = (weight << 1) & mask
        weight = (weight ^ weight << 1) & mask
    f = [constant] + [0] * (size - 1)
    for d in range(1, size, 2):
        for j in range(d, size, d):
            f[j] ^= signed[d]

    # Over F2 each carryless product is a sum of shifts of the other factor.
    for n in points:
        total = 0
        for j in range(n + 1):
            other = q[n - j]
            active = f[j]
            while active:
                bit = active & -active
                total ^= other << (bit.bit_length() - 1)
                active ^= bit
        assert total & mask == (f[n] if n % 2 else 0)
    print("Verified z indices across all X rows", points)


def compare_reference(columns):
    """Compare the first 64 rows to the longer modular-form certificate."""
    rows = reference.certify(reference.lambert_family(), reference.coordinates())
    mask = (1 << len(rows)) - 1
    for k, column in enumerate(columns):
        expected = sum(int(row[k]) << j for j, row in enumerate(rows))
        assert column & mask == expected
    print("Certified X rows, q precision", len(rows), reference.PRECISION)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the polynomial checks")
    ctx.threads = 1
    for size in (64, 512, 1024, 2048):
        start = process_time()
        result = generate(size)
        elapsed = process_time() - start
        check_bounds(result)
        print(
            "X length, q terms, ones, CPU seconds",
            size,
            size // 2,
            sum(v.bit_count() for v in result),
            round(elapsed, 5),
        )
    compare_reference(result)
    check_at_double_precision(result)
