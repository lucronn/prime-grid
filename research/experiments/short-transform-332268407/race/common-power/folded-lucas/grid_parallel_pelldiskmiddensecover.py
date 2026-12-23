"""Check the information loss from shortening the dense grid's congruence."""

from math import isqrt
from time import process_time

import gmpy2 as gmp
import numpy as np
from flint import fmpz

from grid_parallel_pelldiskmiddense import (
    DEGREE,
    SIZE,
    Q,
    R,
    Z,
    field_and_filter,
    literal,
    read_tags,
    tail_from_remainder,
    word,
    word_from_poly,
)

PERIOD = SIZE - 1
DEPTH = Q // 2 - 45


def odd_root(bits):
    """Solve 5x² + 11 = 0 modulo 2^bits, returning x modulo 2^(bits-1)."""
    w = gmp.mpz(1)
    precision = 3
    while precision < bits:
        precision = min(bits, 2 * precision - 2)
        error = gmp.f_mod_2exp(1 + 55 * w**2, precision)
        w = gmp.f_mod_2exp(w * (1 + (error >> 1)), precision - 1)
    x = gmp.f_mod_2exp(11 * w, bits - 1)
    assert gmp.f_mod_2exp(5 * x**2 + 11, bits) == 0
    return x


def tag(q, period, r):
    power = pow(2, q, period)
    return (5 * r**2 + 11 - power) * pow(30 * power, -1, period) % period


def count_rectangle(xlo, xhi, ylo, yhi, q, depth, period):
    """Literal reduced control. Coordinates are open on the left and bottom."""
    x = np.arange(xlo + 1, xhi + 1, dtype=np.int64)
    y = np.arange(ylo + 1, yhi + 1, dtype=np.int64)
    x = x[x**2 % 24 == 1]
    y = y[y**2 % 10 == 1]
    diff = (x[:, None] ** 2 - 1) // 24 + (y**2 - 1) // 10 - ((1 << q) - 16) // 120
    diff = diff.ravel()

    def parity(values, size):
        counts = np.bincount(values, minlength=size)
        assert len(counts) == size
        return sum(1 << int(i) for i in np.flatnonzero(counts % 2))

    stride = 1 << (q - 2)
    true = diff[diff % stride == 0] // stride
    result = [parity(true, period + 1)]
    for k in range(1, depth + 1):
        diff = diff[diff % (1 << k) == 0]
        result.append(parity(diff * pow(stride, -1, period) % period, period))
    return result


def reduced(q, depth):
    """Check unmodified slabs and all four local changes by enumerating pairs."""
    period = 7
    step = 1 << q
    top = 1 + (1 + 30 * period) * step
    dx, dy = 12 * period << depth, 5 * period << depth
    first = 1 + ((4 << (q // 2)) + dx - 1) // dx
    base = np.zeros(depth + 1, dtype=np.int64)
    changes = []
    previous = top
    for slab, left in enumerate(range(0, isqrt(top // 5) + 1, dx)):
        height = dy * (1 + isqrt((top - 5 * left**2 - 1) // (12 * dy**2)))
        base ^= count_rectangle(left, left + dx, 0, height, q, depth, period)
        r = slab - first
        maximum = height
        if 0 <= r < 4:
            x = next(
                x
                for x in range(left + 1, left + dx + 1)
                if x % 3 == 1
                and x % period == r
                and (5 * x**2 + 11) % (8 << depth) == 0
            )
            maximum += dy
            before = count_rectangle(left, x - 1, height, maximum, q, depth, period)
            one = count_rectangle(x - 1, x, height, height + 1, q, depth, period)
            assert before == [0] * (depth + 1)
            assert one == [0] + [1 << tag(q, period, r)] * depth
            changes.append(np.array(one))
        assert maximum <= previous
        assert top <= 5 * left**2 + 12 * height**2
        assert 5 * (left + dx) ** 2 + 12 * maximum**2 < top + 30 * step
        previous = height
    exact = sum(literal(1 + step * (1 + 30 * j)) << j for j in range(period + 1))
    assert base.tolist() == [exact] + [0] * depth
    assert len(changes) == 4
    results = set()
    for mask in range(16):
        data = base.copy()
        for r, change in enumerate(changes):
            if (mask >> r) & 1:
                data ^= change
        assert data[0] == exact and np.all(data[1:] == data[1])
        results.add(int(data[1]))
    assert len(results) == 16
    print(
        "Reduced q, depth, exact indices, shortened results",
        q,
        depth,
        [i for i in range(period + 1) if (exact >> i) & 1],
        len(results),
    )


def geometry():
    """Use units of 2^DEPTH to verify the full-size bounds with small integers."""
    scale = 1 << (Q // 2 - DEPTH)
    dx, dy = 12 * PERIOD, 5 * PERIOD
    top = (1 + 30 * PERIOD) * scale**2
    # The omitted 1 / 2^(2*DEPTH) is strictly between 0 and 1.
    count = 1 + isqrt(top // (5 * dx**2))
    first = 1 + (16384 * scale + dx - 1) // dx
    assert first + DEGREE < count
    assert 17 * ((first - 1) * dx) ** 2 > top
    # The upper corner increases the weighted norm by < 22 Q.
    radius = 5 * dx**2 + 12 * (2 * dy) ** 2
    assert 0 < radius < 22 * scale**2
    assert 4 * (top + 1) * radius < (22 * scale**2 - radius) ** 2
    previous = None
    for slab in range(first - 1, first + DEGREE):
        left = slab * dx
        height = dy * (1 + isqrt((top - 5 * left**2) // (12 * dy**2)))
        if previous is not None:
            assert height + dy <= previous
        assert 5 * left**2 + 12 * height**2 > top
        assert 5 * (left + dx) ** 2 + 12 * (height + dy) ** 2 < top + 30 * scale**2
        previous = height
    print("Slabs, first special slab, depth", count, first, DEPTH)


def columns():
    """Lift the actual dyadic root once and solve the remaining small CRT parts."""
    root = odd_root(DEPTH + 3)
    modulus = 3 * PERIOD
    rem = int(root % modulus)
    step = pow(2, DEPTH + 2, modulus)
    inverse = pow(step, -1, modulus)
    for r in range(DEGREE):
        target = r + PERIOD * ((1 - r) * pow(PERIOD, -1, 3) % 3)
        offset = (target - rem) * inverse % modulus
        position = rem + step * offset
        assert position % PERIOD == r and position % 3 == 1
        yield tag(Q, PERIOD, r)


def eliminate(basis, value, mask):
    while value:
        pivot = value.bit_length() - 1
        if pivot not in basis:
            break
        vector, choices = basis[pivot]
        value ^= vector
        mask ^= choices
    return value, mask


def prize():
    geometry()
    field = field_and_filter()
    basis = {}
    tags = list(columns())
    for r, exponent in enumerate(tags):
        vector = word_from_poly(Z.pow_mod(exponent, R))
        vector, mask = eliminate(basis, vector, 1 << r)
        assert vector
        basis[vector.bit_length() - 1] = vector, mask
    assert len(basis) == DEGREE
    # Confirm a false hit directly in the field, independently of polynomial reduction.
    value, choices = eliminate(basis, 1 << 10, 0)
    assert not value
    selected = [e for r, e in enumerate(tags) if choices >> r & 1]
    for odd in range(1, 16, 2):
        point = field.gen() ** odd
        assert sum((point**e for e in selected), field.zero()) == point**10
    residue = sum((Z.pow_mod(e, R) for e in selected), Z * 0)
    assert residue == Z**10
    tail = tail_from_remainder(residue, SIZE)
    assert read_tags(tail, SIZE, field) == [word(field.gen() ** 10)]
    p = 665_765_279
    assert fmpz(p).is_prime() and p % 120 == 119
    assert (1 + 301 * pow(2, Q, p**2)) % p**2 == 12_699_440 * p
    print(
        "Rank, toggles for j=10, tail",
        len(basis),
        len(selected),
        hex(word_from_poly(tail)),
    )
    print("Toggle bitset", hex(choices))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    start = process_time()
    reduced(20, 1)
    reduced(24, 3)
    prize()
    print("CPU seconds", process_time() - start)
