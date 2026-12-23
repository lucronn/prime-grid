"""Collapse reflected triangular groups to polynomial weights on one common series."""

from math import isqrt
from time import process_time

import numpy as np
from flint import ctx, nmod_poly

from proth_diffusion_moments import mu
from proth_diffusion_pascalcode import alphabet
from proth_diffusion_pascalrank import packed, square_row
from proth_diffusion_pascalstrips import sweep
from proth_diffusion_scalar import monomials, multiply, power
from proth_diffusion_weightsections import in_delta
from proth_eta import COUNT, DEPTH, EXPONENT, pentagonal
from proth_eta_paths import substitute


def parameters(size):
    s = nmod_poly([int(isqrt(3 * i + 1) ** 2 == 3 * i + 1) for i in range(size)], 2)
    y = s.mul_low(s, size).mul_low(s, size).left_shift(1).truncate(size)
    return s, y


def split(poly):
    coefficients = poly.coeffs()
    return (nmod_poly(coefficients[i::2], 2) for i in (0, 1))


def inverse_table(y, size):
    """Fixed multipliers for writing many binary series in the Y coordinate."""
    assert size >= 1 and size & (size - 1) == 0
    data = []
    while size >= 2:
        low, high = split(y.truncate(size))
        size //= 2
        data.append((low, high.inverse_series_trunc(size), size))
    return data


def in_coordinate(poly, data):
    """Find B such that B(Y(z))=poly(z), using binary sections."""
    bits = bytearray(1 << len(data))

    def visit(parent, depth, offset, stride):
        if depth == len(data):
            bits[offset] = int(parent[0])
            return
        low, inv, n = data[depth]
        even, odd = split(parent)
        right = odd.mul_low(inv, n)
        left = even + low.mul_low(right, n)
        visit(left, depth + 1, offset, 2 * stride)
        visit(right, depth + 1, offset + stride, 2 * stride)

    visit(poly, 0, 0, 1)
    return int.from_bytes(
        np.packbits(np.frombuffer(bits, dtype=np.uint8), bitorder="little").tobytes(),
        "little",
    )


def index_map(width):
    """u=(v^{-2}-17)/24 modulo width/2 on positive odd v < width."""
    count = width // 2
    result = []
    for v in range(1, width, 2):
        numerator = pow(v * v, -1, 4 * width) - 17
        assert numerator % 8 == 0
        result.append((numerator // 8) * pow(3, -1, count) % count)
    assert sorted(result) == list(range(count))
    return result


def differences(rows):
    """Change indicator rows into moments with weight [u & j == 0]."""
    result = list(rows)
    stride = 1
    while stride < len(rows):
        for i in range(len(rows)):
            if i & stride:
                result[i] ^= result[i - stride]
        stride *= 2
    return result[::-1]


def traces(width):
    """Generate the rotated class series, divide by F and undo Y."""
    count = width // 2
    degree = 4 * mu(count - 1)
    size = 1 << (degree + 32).bit_length()
    p = nmod_poly(pentagonal(1, size), 2).inverse_series_trunc(size)
    odd = [i for i, c in enumerate(p) if c]
    rows = [bytearray(size) for _ in range(count)]
    third = pow(3, -1, count)
    for h in range(isqrt(size // 3) + 1):
        v = h * (h + 1) // 2
        unit = pow(1 + 8 * v, -1, count)
        for i in odd:
            k = i + 6 * v
            if k >= size:
                break
            u = (i + third * v) * unit % count
            rows[u][k] ^= 1
    s, y = parameters(size)
    euler = nmod_poly(pentagonal(1, size), 2)
    f = euler.mul_low(s, size).mul_low(s, size)
    assert f == nmod_poly(list(square_row(size)), 2)
    inv = f.inverse_series_trunc(size)
    table = inverse_table(y, size)
    classes = []
    for row in rows:
        normalized = nmod_poly(list(row), 2).mul_low(inv, size)
        classes.append(in_coordinate(normalized, table))
    assert all(x.bit_length() == degree + 1 for x in classes)
    moments = differences(classes)
    assert all(x.bit_length() == 4 * mu(j) + 1 for j, x in enumerate(moments))
    assert differences(moments[::-1])[::-1] == classes
    return classes, moments


def moment_control(width, moments):
    """Independent binomial expansion at the Euler and triangular factors."""
    count = width // 2
    size = 256
    euler = pentagonal(1, size)
    squares = [j for j in range(size) if isqrt(8 * j + 1) ** 2 == 8 * j + 1]

    def pascal(terms):
        return [sum(1 << k for k, i in terms if i & j == j) for j in range(count)]

    erows = pascal([(k, k) for k, b in enumerate(euler) if b])
    trows = pascal([(6 * v, v) for v in squares if 6 * v < size])
    einv = power(erows[0], -1, size)
    tinv = power(trows[0], -1, size)
    # E(z)/E(z(1+w)) is reciprocal in the marking variable.
    denominator = [multiply(einv, row, size) for row in erows]
    left = [1]
    for i in range(1, count):
        x = 0
        for j in range(1, i + 1):
            x ^= multiply(denominator[j], left[i - j], size)
        left.append(x)
    right = [multiply(tinv, row, size) for row in trows]
    y = packed(map(int, parameters(size)[1]))
    powers = [1]
    for _ in range(1, size):
        powers.append(multiply(powers[-1], y, size))
    third = pow(3, -1, count)
    for j, poly in enumerate(moments):
        # Coefficients in binom(i,a) binom(v,b) by two finite differences.
        rows = []
        for i in range(count):
            bits = 0
            for v in range(count):
                u = (i + v * third) * pow(1 + 8 * v, -1, count) % count
                if not u & j:
                    bits |= 1 << v
            for b in range(count.bit_length() - 1):
                jump = 1 << b
                mask = ((1 << count) - 1) // ((1 << jump) + 1)
                bits ^= (bits & mask) << jump
            rows.append(bits)
        coeffs = differences(rows)[::-1]
        assert coeffs[0] >> j == 1
        check = 0
        for a, coeff in enumerate(coeffs):
            for b in monomials(coeff):
                assert a + b <= j
                check ^= multiply(left[a], right[b], size)
        want = 0
        for exponent in monomials(poly % (1 << size)):
            want ^= powers[exponent]
        assert check == want
    print("Independent moment checks, precision", count, size)


def mixed_terms(poly):
    """Reduce U W^(8a) using the leading terms of dyadic powers of t_9."""
    pending = sum(1 << (2 + 3 * k) for k in monomials(poly))
    terms = []
    while pending:
        a = pending.bit_length() - 1
        expansion = 1 << (a % 4)
        # The low digit uses U, t9, U W^16 or t9 W^16, respectively.
        cost = 1 + int(a % 4 >= 2)
        place = 4
        while place <= a:
            digit = a // place % 4
            if digit == 3:
                expansion = (expansion << (3 * place)) ^ (expansion << (9 * place // 4))
            elif digit:
                expansion <<= digit * place
            cost += int(bool(digit))
            place *= 4
        assert expansion.bit_length() == a + 1
        pending ^= expansion
        terms.append((a, cost))
    return terms


def mask_controls(classes, moments):
    """Exhaust small mask spaces in Gray order, checking every support size."""
    count = len(classes)
    s = count.bit_length()
    for j, poly in enumerate(moments):
        a, b = split_polynomial(poly)
        assert b.bit_length() == mu(j) + 1
        assert a.bit_length() == (mu(j - 1) + 1 if j else 0)
    for poly in classes:
        assert max(cost for _, cost in mixed_terms(poly)) == s + 1
    assert moments[0] == 1
    if count > 16:
        return
    current = 0
    rows = [split_polynomial(poly) for poly in classes]
    first = second = 0
    minima = [2 * s + 1] * (count + 1)
    pivots = {4 * mu(i): i for i in range(count)}
    for step in range(1, 1 << count):
        bit = (step & -step).bit_length() - 1
        current ^= classes[bit]
        first ^= rows[bit][0]
        second ^= rows[bit][1]
        size = (step ^ (step >> 1)).bit_count()
        pivot = pivots[current.bit_length() - 1]
        assert second.bit_length() == mu(pivot) + 1
        assert first.bit_length() == (mu(pivot - 1) + 1 if pivot else 0)
        assert (first == 0) == (size == count)
        floor = s + 2 - size.bit_length()
        assert 2 + pivot.bit_count() >= floor
        minima[size] = min(minima[size], 2 + pivot.bit_count())
    for p in range(s):
        assert minima[1 << p] == s + 1 - p
    print(
        "Mask count, minimum mixed bounds at power-of-two sizes",
        (1 << count) - 1,
        [minima[1 << p] for p in range(s)],
    )


def prefix(size):
    """Compute A by reverting the Euler series, then dividing by 1+X."""
    _, y = parameters(size)
    euler = nmod_poly(pentagonal(1, size), 2)
    value = in_coordinate(euler, inverse_table(y, size))
    step = 1
    mask = (1 << size) - 1
    while step < size:
        value ^= (value << step) & mask
        step *= 2
    return value


def output_columns(width):
    """Binary matrix for S(z)^2 (1+Y(z)) V(Y(z))."""
    s, y = parameters(width)
    col = s.mul_low(s, width).mul_low(1 + y, width)
    columns = []
    for _ in range(width):
        columns.append(packed(map(int, col)))
        col = col.mul_low(y, width)
    return columns


def split_polynomial(poly):
    """Write f(X) = B(M) + (1+X^2) A(M), where M=X(1+X)^3."""
    a = b = 0
    place = 1
    while poly:
        # 1/M = (1+X) X^-5 / (1+X^-4). Sum the geometric series by doubling.
        quotient = (poly ^ (poly << 1)) >> 5
        shift = 4
        while shift < quotient.bit_length():
            quotient ^= quotient >> shift
            shift *= 2
        remainder = (
            poly ^ (quotient << 1) ^ (quotient << 2) ^ (quotient << 3) ^ (quotient << 4)
        )
        assert remainder in (0, 1, 4, 5)
        if remainder & 4:
            a |= place
            b |= place
        if remainder & 1:
            b ^= place
        poly = quotient
        place <<= 1
    return a, b


def chain_offset(index):
    return 2 * (4**index - 1) // 3


def delta_source(size):
    """Revert E in Delta coordinates once for all depths."""
    delta = nmod_poly([int(i % 2 and isqrt(i) ** 2 == i) for i in range(size)], 2)
    euler = nmod_poly(pentagonal(1, size), 2)
    result = in_coordinate(euler, inverse_table(delta, size))
    check = 16384
    direct = sum(1 << i for i, c in enumerate(pentagonal(1, check)) if c)
    assert result % (1 << check) == in_delta(direct, check)
    return result


def layer_control(depth, size, layers):
    """Count positive pairs without congruence lifting, grouped by even valuation."""
    reference = [0] * (depth + 1)
    for t in range(size):
        number = 1 + ((3 * t + 2) << (2 * depth + 3))
        for y in range(1, isqrt(number) // 4 + 1):
            square = number - 16 * y * y
            if square and isqrt(square) ** 2 == square:
                a = min(depth, (y & -y).bit_length() - 1)
                reference[a] ^= 1 << t
    assert reference == layers
    return [row.bit_count() for row in layers]


def delta_compare(depth, classes, source, length, reference):
    """Apply the two polynomials to the same source, then separate its levels."""
    started = process_time()
    step = 4**depth
    offset = chain_offset(depth)
    max_degree = (step - 4) // 12
    size = length * step
    source &= (1 << size) - 1
    series = sum(
        1 << chain_offset(i) for i in range(size.bit_length()) if chain_offset(i) < size
    )
    product = multiply(source, series, size)
    euler = sum(1 << i for i, c in enumerate(pentagonal(1, length)) if c)
    factor = power(euler, 16, length)

    def restore(bits):
        row = sum(((bits >> (step * t + offset)) & 1) << t for t in range(length))
        return multiply(factor, substitute(row, length), length)

    first = windows(source, length, step, offset, max_degree)
    second = windows(product, length, step, offset, max_degree)
    split = [split_polynomial(row) for row in classes]
    prepared = process_time()
    answers = []
    for a, b in split:
        row = 0
        for i, (v, w) in enumerate(zip(first, second, strict=True)):
            bit = ((a & v) ^ (b & w)).bit_count() % 2
            row |= bit << i
        answers.append(multiply(factor, substitute(row, length), length))
    applied = process_time()
    assert answers == reference
    for i, (a, b) in enumerate(split):
        assert b.bit_length() == max_degree + 1
        assert a.bit_length() <= max_degree
        low = a ^ multiply(b, series, offset + 1)
        assert low >> chain_offset(depth - 1) & ((1 << (max_degree + 1)) - 1) == b
        assert (
            restore(multiply(source, a, size) ^ multiply(product, b, size))
            == reference[i]
        )
    layers = [restore(source << chain_offset(i)) for i in range(depth)]
    tail = series >> offset << offset
    layers.append(restore(multiply(source, tail, size)))
    total = 0
    for row in layers:
        total ^= row
    assert total == restore(product)
    offsets = {chain_offset(i) for i in range(depth + 1)}
    assert all((k & ~(4 * k + 2) == 0) == (k in offsets) for k in range(step))
    print(
        "Delta depth, setup/apply CPU ms, odd labels per layer",
        depth,
        round((prepared - started) * 1000, 4),
        round((applied - prepared) * 1000, 4),
        layer_control(depth, length, layers),
    )


def windows(bits, length, step, offset, degree):
    """Read the source backwards from each requested index through degree."""
    mask = (1 << (degree + 1)) - 1
    result = []
    for t in range(length):
        start = step * t + offset - degree
        word = (bits >> start) & mask
        result.append(int(format(word, f"0{degree + 1}b")[::-1], 2))
    return result


def compare(depth, classes, field, source):
    """Evaluate all reflected groups and independently count the square pairs."""
    length = 64
    width = 1 << depth
    step = width * width
    offset = chain_offset(depth)
    size = step * length
    degree = (step - 4) // 3
    start = process_time()
    a = prefix(size)
    ready = process_time()
    inputs = windows(a, length, step, offset, degree)
    columns = output_columns(length)
    answers = []
    for poly in classes:
        value = 0
        for w, col in zip(inputs, columns, strict=True):
            if (poly & w).bit_count() % 2:
                value ^= col
        answers.append(value)
    applied = process_time()
    p = nmod_poly(pentagonal(1, size), 2).inverse_series_trunc(size)
    prepared = process_time()
    reference = [0] * len(classes)
    group = index_map(width)
    for i in range(isqrt((size - 1) // 3) + 1):
        j = 3 * i * (i + 1)
        first = (j - offset + step - 1) // step
        b = min(i % width, width - 1 - i % width)
        for t in range(first, length):
            if p[t * step + offset - j]:
                reference[group[b]] ^= 1 << t
    complete = process_time()
    assert answers == reference
    value = 0
    for word in answers:
        value ^= word
    m = 2 * depth + 3
    sweep_start = process_time()
    raw, primitive, _ = sweep(m, length)
    swept = process_time()
    assert value == packed(raw)
    actual = sum((field.gen() ** t for t in monomials(value)), field.zero())
    primes = []
    direct_start = process_time()
    for t in range(length):
        number = 1 + ((3 * t + 2) << m)
        primes.append(pow(3, (number - 1) // 2, number) == number - 1)
    direct_end = process_time()
    assert list(primitive) == primes
    delta_compare(depth, classes, source, length, reference)
    print(
        "Depth, full label comparisons, word, primes",
        depth,
        len(classes) * length,
        hex(packed(actual.to_list())),
        sum(primes),
    )
    print(
        "CPU ms: A, apply, partition, group, sweep, direct Proth",
        [
            round((b - a) * 1000, 4)
            for a, b in (
                (start, ready),
                (ready, applied),
                (applied, prepared),
                (prepared, complete),
                (sweep_start, swept),
                (direct_start, direct_end),
            )
        ],
    )


def run():
    ctx.threads = 1
    start = process_time()
    previous = []
    previous_classes = []
    old_order = []
    field = alphabet(20)
    before = process_time()
    source = delta_source(64 * 4**6)
    print(
        "Delta source incl. independent check, CPU", round(process_time() - before, 5)
    )
    for depth in range(1, 7):
        width = 1 << depth
        before = process_time()
        classes, moments = traces(width)
        elapsed = process_time() - before
        order = index_map(width)
        if previous:
            assert moments[: len(previous)] == previous
            for i, u in enumerate(old_order):
                assert (
                    previous_classes[u]
                    == classes[order[i]] ^ classes[order[width // 2 - 1 - i]]
                )
        previous, old_order, previous_classes = moments, order, classes
        weights = [v.bit_count() for v in classes]
        print(
            "Width, degree, min/max terms, last moment terms, build CPU",
            width,
            4 * mu(width // 2 - 1),
            min(weights),
            max(weights),
            moments[-1].bit_count(),
            round(elapsed, 5),
        )
        mask_controls(classes, moments)
        if width == 64:
            moment_control(width, moments)
        if depth >= 3:
            compare(depth, classes, field, source)
    assert 3 * 110_730_943 == EXPONENT + 22
    assert 40 * (1 << 22) < 3 * COUNT - 1
    assert 2 * DEPTH + 3 == EXPONENT
    print("Total CPU", round(process_time() - start, 5))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    run()
