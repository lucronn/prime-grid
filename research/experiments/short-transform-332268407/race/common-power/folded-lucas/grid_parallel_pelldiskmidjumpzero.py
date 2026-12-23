"""Jointly evaluate the quadratic midpoint sections using a low-word affine lift."""

from dataclasses import dataclass
from math import isqrt, prod
from time import process_time

from flint import ctx, fmpz_mat

from grid_parallel_pelldiskmidnine import SIZE, Q, compressed_bit, label
from grid_parallel_pelldiskmidsection import offset


@dataclass
class Work:
    tested: int = 0
    grid: int = 0
    inner: int = 0
    exact: int = 0


def horizontal(u):
    return 16 * u * u + 11 * u


def vertical(v):
    return 2 * v * v + v


def cross(left, right):
    x, y, z = left
    a, b, c = right
    return y * c - z * b, z * a - x * c, x * b - y * a


def coefficient_range(dual, box, modulus):
    """Enclose one coordinate in a basis of positive determinant modulus."""
    low = high = 0
    for d, (left, right) in zip(dual, box, strict=True):
        low += min(d * left, d * right)
        high += max(d * left, d * right)
    return range(-((-low) // modulus), high // modulus + 1)


def lift(modulus, length, span, slope, shift, carry, work):
    """Enumerate high words x,y and interval slots w with x=carry+slope*y+shift*w mod M."""
    scales = (2 * span, span, length // 2)
    matrix = fmpz_mat(
        [
            [modulus * scales[0], 0, 0],
            [slope * scales[0], scales[1], 0],
            [shift * scales[0], 0, scales[2]],
        ]
    )
    reduced = matrix.lll(gram="exact")
    rows = [tuple(map(int, row)) for row in reduced.tolist()]
    # Explicit defect bound used in the count of tested triples.
    determinant = modulus * prod(scales)
    assert 3 * prod(sum(x * x for x in row) for row in rows) < 8 * determinant**2
    basis = []
    for row in rows:
        assert all(x % scale == 0 for x, scale in zip(row, scales, strict=True))
        a, b, c = (x // scale for x, scale in zip(row, scales, strict=True))
        assert (a - slope * b - shift * c) % modulus == 0
        basis.append((a, b, c))
    dual = [
        cross(basis[1], basis[2]),
        cross(basis[2], basis[0]),
        cross(basis[0], basis[1]),
    ]
    det = sum(x * y for x, y in zip(basis[0], dual[0], strict=True))
    assert abs(det) == modulus
    if det < 0:
        dual = [tuple(-x for x in v) for v in dual]
    box = (
        (-length // 8 - carry, length // 8 - 1 - carry),
        (-length // 2, length // 2 - 1),
        (0, span - 1),
    )
    ranges = [coefficient_range(col, box, modulus) for col in dual]
    if any(r.start >= r.stop for r in ranges):
        return
    work.tested += prod(r.stop - r.start for r in ranges)
    (x1, y1, z1), (x2, y2, z2), (x3, y3, z3) = basis
    for a in ranges[0]:
        for b in ranges[1]:
            x = carry + a * x1 + b * x2
            y = a * y1 + b * y2
            z = a * z1 + b * z2
            for c in ranges[2]:
                u, v, w = x + c * x3, y + c * y3, z + c * z3
                if (
                    -length // 8 <= u < length // 8
                    and -length // 2 <= v < length // 2
                    and 0 <= w < span
                ):
                    yield u, v, w


def shared(top, bits, length, span, work):
    """Stream every candidate for all labels before checking the outer section."""
    modulus = 1 << bits
    inverse = pow(11, -1, 16)
    for v in range(modulus):
        rhs = top - vertical(v)
        u = rhs * inverse % 16
        precision = 4
        while precision < bits:
            precision = min(bits, 2 * precision)
            scale = 1 << precision
            correction = (rhs - horizontal(u)) * pow(32 * u + 11, -1, scale)
            u = (u + correction) % scale
        difference, rem = divmod(rhs - horizontal(u), modulus)
        assert rem == 0
        unit = pow(32 * u + 11, -1, modulus)
        slope = -(4 * v + 1) * unit % modulus
        shift = 5 * length * unit % modulus
        carry = difference * unit % modulus
        for x, y, w in lift(modulus, length, span, slope, shift, carry, work):
            yield u + modulus * x, v + modulus * y, w


def direct(top, bits, length, span):
    """Independent sweep over signed u, lifting a vertical root one bit at a time."""
    modulus = 1 << bits
    period = modulus * length
    quotient = modulus // length
    inverse = pow(5, -1, quotient)
    for u in range(-period // 8, period // 8):
        rhs = top - horizontal(u)
        v = 0
        for i in range(period.bit_length() - 1):
            if (vertical(v) - rhs) >> i & 1:
                v |= 1 << i
        if 2 * v >= period:
            v -= period
        delta, rem = divmod(vertical(v) - rhs, period)
        assert rem == 0
        w = delta * inverse % quotient
        if w < span:
            yield u, v, w


def finish(points, top, t, period, size, work):
    """Keep actual addresses, complete the inner sections, then check the final index."""
    answers = 0
    for u, v, w in points:
        ell = isqrt(1 + 40 * w)
        if ell**2 != 1 + 40 * w or ell % 10 != 1:
            continue
        j = (ell - 1) // 10
        assert 0 <= j < size and offset(j) == 5 * w
        work.grid += 1
        high, rem = divmod(
            top + 5 * period * w - horizontal(u) - vertical(v), period * t
        )
        if rem:
            continue
        work.inner += 1
        if high == j:
            answers ^= 1 << j
            work.exact += 1
    return answers


def compare(q, size, bits):
    t = 1 << (q // 2)
    period = t * t // 8
    modulus = 1 << bits
    length = period // modulus
    span = offset(size - 1) // 5 + 1
    assert q % 8 == 6 and 8 <= length and length * span < modulus
    assert modulus >= 16 * length and 4 * (1 + 10 * (size - 1)) < t
    assert period * t % (modulus**2) == 0
    top = (label(t, 0) - 129) // 64
    work = Work()
    start = process_time()
    points = list(shared(top, bits, length, span, work))
    elapsed = process_time() - start
    start = process_time()
    other = list(direct(top, bits, length, span))
    baseline = process_time() - start
    assert sorted(points) == sorted(other)
    assert len(points) <= modulus + (2 * span - 1) * (
        length * (length - 1) // 2 + 2 * length * (length.bit_length() - 1)
    )
    assert work.tested <= 125 * modulus + 3168 * span * length**2
    answers = finish(points, top, t, period, size, work)
    expected = sum(compressed_bit(label(t, j)) << j for j in range(size))
    assert answers == expected
    print(
        "q, labels, rows, tested, inside, grid, inner, exact, marks, lift / direct ms",
        q,
        size,
        modulus,
        work.tested,
        len(points),
        work.grid,
        work.inner,
        work.exact,
        hex(answers),
        round(elapsed * 1000, 3),
        round(baseline * 1000, 3),
    )


def prize():
    assert Q == 166_096_406 and SIZE == 1 << 27
    span = offset(SIZE - 1) // 5 + 1
    bits = (2 * (Q - 3) + span.bit_length() + 2) // 3
    high = Q - 3 - bits
    assert (span.bit_length(), bits, high) == (56, 110_730_954, 55_365_449)
    assert high >= 3 and bits == 2 * high + 56
    assert 2 * bits <= Q - 3 + Q // 2
    assert 2 * bits - (Q - 3 + 58) == 55_365_447
    assert Q - 3 + Q // 2 - 2 * bits == 27_682_698
    assert 3 * 10000**3 < 8 * (9900 - 51**2) ** 3
    print("Interval slots, row exponent, high bits", span, bits, high)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    prize()
    for args in ((14, 4, 8), (22, 4, 13), (22, 8, 14), (22, 8, 15)):
        compare(*args)
    print("CPU seconds", process_time() - start)
