"""Joint parity tables and explicit pointwise collisions for the Mersenne sphere."""

import resource
from itertools import product
from time import process_time

import numpy as np


def f(a):
    return a + 2 * a * a


def move(point, sign, modulus):
    x, y, z = point
    return (
        2 * y % modulus,
        (3 * z + sign * x) % modulus,
        (sign * x - z) % modulus,
    )


def follow(point, signs, modulus):
    for sign in signs:
        point = move(point, sign, modulus)
    return point


def index(point, m):
    x, y, z = point
    assert x % 8 == 2 and y % 4 == z % 4 == 1
    return ((x - 2) // 8) % m, ((y - 1) // 4) % m


def suffix(cell, bits, k):
    """Recover successive signs by undoing the norm and the two known digits."""
    a, b = cell
    reverse = []
    for width in range(bits, 0, -1):
        m = 1 << width
        height = pow(2, 2 * k - 5, m)
        delta = (a + b + 1) % 2
        sign = 2 * delta - 1
        t = b - delta
        rhs = 3 * (height - 1 - f(a)) - 3 * t - 2 * t * t
        assert rhs % 2 == 0
        slope = 6 - 3 * sign - 4 * sign * t
        reverse.append(sign)
        if m > 2:
            inv = pow(slope, -1, m // 2)
            x = 0
            for _ in range((width + 2) // 4):
                x = ((rhs // 2 - 16 * x * x) * inv) % (m // 2)
            assert (slope * x + 16 * x * x - rhs // 2) % (m // 2) == 0
            a, b = x, a % (m // 2)
        k -= 1
    return tuple(reversed(reverse))


def state_checks(bits):
    m = 1 << bits
    r = np.arange(m)
    inverse = np.empty_like(r)
    inverse[3 * f(r) % m] = r
    a, b = np.indices((m, m)).reshape(2, -1)
    state = np.zeros(m * m, dtype=np.uint8)
    state[m - 1] = 1
    edge = m + bits + 1
    tables = {}
    for k in range(2, edge + 2):
        assert bool(state.any()) == (k <= edge)
        if k == edge:
            assert state.all()
        if edge - k <= m // 3:
            tables[edge - k] = state
        height = pow(2, 2 * k - 3, m)
        if height or k == max(2, (bits + 4) // 2):
            c = inverse[(height - 1 - 4 * f(a) - f(b)) % m]
            moves = (m * b + (3 * c + 1 + 2 * a) % m, m * b + (3 * c - 2 * a) % m)
        state = (
            sum(
                np.bincount(ix, weights=state, minlength=m * m).astype(np.uint8)
                for ix in moves
            )
            & 1
        )
    parent = np.empty_like(a)
    if m > 2:
        small = m // 2
        for ix in moves:
            parent[ix] = (a % small) * small + b % small
        for ix in moves:
            assert (parent[ix] == (a % small) * small + b % small).all()
    return tables, parent


def parity_checks():
    count = 0
    prior = {}
    for bits in range(1, 9):
        current, parent = state_checks(bits)
        m = 1 << bits
        for d in range((m // 2 - 3) // 3 + 1):
            assert np.array_equal(current[d], prior[d][parent])
            count += m * m
        prior = current
    print("Sharp table edges through 256, cell reductions", count)


def length(bits):
    assert bits >= 2
    return bits * bits + 5 * bits - 4


def word(value, tail):
    low = value & 3
    signs = [-1] * low + [1] * (3 - low + 5)
    for j in range(len(tail) - 2):
        if value >> (j + 2) & 1:
            signs += [-1] + [1] * (j + 1) + [-1]
        else:
            signs += [1, -1] + [1] * j + [-1]
        signs += [1] * (j + 6)
    signs += tail
    assert len(signs) == length(len(tail))
    return signs


def small_words():
    checks = 0
    for bits in range(2, 7):
        m = 1 << bits
        for prefix in ((), (1,), (-1,), (-1, 1)):
            start = follow((2, -3, 1), prefix, 8 * m)
            k = 2 + len(prefix) + length(bits)
            cells = set()
            for tail in product((1, -1), repeat=bits):
                for value in range(m):
                    target = follow(start, word(value, tail), 8 * m)
                    cell = index(target, m)
                    assert suffix(cell, bits, k) == tail
                    cells.add(cell)
            assert len(cells) == m * m
            checks += len(cells)
    print("Exhaustive constructive hits", checks)


def plus_power(point, exponent, modulus):
    matrix = ((0, 2, 0), (1, 0, 3), (1, 0, -1))

    def apply(vector):
        return tuple(
            sum(x * y for x, y in zip(row, vector, strict=True)) % modulus
            for row in matrix
        )

    while exponent:
        if exponent & 1:
            point = apply(point)
        columns = [apply(col) for col in zip(*matrix, strict=True)]
        matrix = tuple(zip(*columns, strict=True))
        exponent //= 2
    return point


def prize():
    p = 332_192_831
    k = p // 2
    assert p > 2**28
    for width in (12_430, 12_885):
        print(
            "Width, block, remaining prefix",
            width,
            length(width),
            k - 2 - length(width),
        )
    assert k - 2 - length(12_430) > p // 29
    bits = 64
    modulus = 1 << (bits + 21)
    cell = (0, 0)
    tail = suffix(cell, bits, k)
    for initial in (1, -1):
        start = move((2, -3, 1), initial, modulus)
        start = plus_power(start, k - 3 - length(bits), modulus)

        def finish(value, prefix=start):
            return follow(prefix, word(value, tail), modulus)

        value = next(v for v in range(4) if index(finish(v), 4)[1] == 0)
        for j in range(2, bits):
            if index(finish(value), 1 << (j + 1))[1]:
                value |= 1 << j
        point = finish(value)
        assert index(point, 1 << bits) == cell
        x, y, z = point
        assert (x * x + y * y + 3 * z * z) % modulus == 0
        assert (x - y - 1) % (1 << (bits + 2)) == 0
        high = ((x - y - 1) >> (bits + 2)) % 65536
        assert high and (-x - y - 1) % 8
        print(
            "First sign, 64-bit choices, next 16 bits of difference",
            initial,
            hex(value),
            hex(high),
        )


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (6, 7))
    start = process_time()
    parity_checks()
    small_words()
    prize()
    print("CPU seconds", process_time() - start)
