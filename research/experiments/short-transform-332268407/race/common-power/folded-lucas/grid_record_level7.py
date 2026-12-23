"""Level-seven odd trace filter and the eight signed classes modulo 32."""
from functools import cache
from itertools import product
from math import isqrt
from time import process_time

import numpy as np
from flint import ctx, nmod_poly

from grid_igusa_witt import POLYS, field


DEGREE = 332_192_849
SIZE = 102
# The coefficient polynomials are symmetric in the three marker variables.
# Retain one representative of each multidegree through (1, 2, 4).
SLOTS = [(i, j, k, r) for i in range(2) for j in range(i, 3) for k in range(j, 5) for r in (0, 1)]
ZERO = (0, 0, 0, 0)


def splits(index):
    for left in product(*(range(i+1) for i in index)):
        right = [i-j for i, j in zip(index, left)]
        yield (*sorted(left[:3]), left[3]), (*sorted(right[:3]), right[3])


SPLITS = {index: list(splits(index)) for index in SLOTS}


def matrix(poly):
    """Entry i,j is coefficient 2*i-j of the digit polynomial."""
    size = np.arange(1, SIZE+1)
    index = 2*size[:, None]-size[None, :]
    data = np.zeros(2*SIZE+1, np.uint8)
    assert len(poly) <= SIZE+1
    data[:len(poly)] = [int(c) for c in poly]
    return np.where(index < 0, 0, data[index])


def digit_pair():
    x = nmod_poly([0, 1], 2)
    f = x**7*(1+x)**7*(1+x+x**3)
    g = (1+x+x**2)**12

    twist = ((1+x+x*x)**3, x**3*(1+x)**2)

    def digit(base):
        result = {}
        for index in SLOTS:
            if max(index) <= 1:
                k = sum(index[:3])
                result[index] = matrix(base*f**k*g**(3-k)*twist[index[3]])
        return result

    return digit(f), digit(g)


def row_lookup(mat):
    """All 256 binary sums of each eight-row block, for fast packed products."""
    width = (SIZE+7)//8
    rows = np.zeros((8*width, width), np.uint8)
    rows[:SIZE] = np.packbits(mat, axis=1, bitorder="little")
    blocks = rows.reshape(width, 8, width)
    sums = np.zeros((width, 256, width), np.uint8)
    for bit in range(8):
        start = 1 << bit
        sums[:, start:2*start] = sums[:, :start] ^ blocks[:, bit:bit+1]
    return sums


def multiply(a, b):
    # Sum products of coefficient matrices using eight-column lookups over F_2.
    packed = {i: np.packbits(m, axis=1, bitorder="little") for i, m in a.items()}
    tables = {j: row_lookup(m) for j, m in b.items()}
    positions = np.arange((SIZE+7)//8)
    result = {}
    for index, terms in SPLITS.items():
        total = np.zeros((SIZE, len(positions)), np.uint8)
        for i, j in terms:
            if i in a and j in b:
                selected = tables[j][positions, packed[i]]
                total ^= np.bitwise_xor.reduce(selected, axis=1)
        result[index] = np.unpackbits(total, axis=1, count=SIZE, bitorder="little")
    return result


def moment_trace(a, b):
    """Trace of a product via entrywise pairing, with no dense final product."""
    moments = {}
    for index, terms in SPLITS.items():
        value = 0
        for i, j in terms:
            if i in a and j in b:
                value ^= int(np.sum(a[i].T & b[j])) & 1
        moments[index] = value
    return moments


def parity_table(moments, twist):
    """Project the three high trace bits given by e1, e2 and the carry bit."""
    def moment(i, j, k):
        return moments[(*sorted((i, j, k)), twist)]

    table = []
    for label in range(8):
        first = label & 1
        second = (label >> 1) & 1
        high = label >> 2
        total = 0
        for i in ((1,) if first else (0, 1)):
            for j in ((2,) if second else (0, 2)):
                total ^= moment(i, j, 4)
                if first:
                    total ^= moment(i, j, 3)
                if high == (1-first)*second:
                    total ^= moment(i, j, 0)
        table.append(total)
    return table


def check_period(even, odd):
    """Check constant and first-order blocks using ordinary binary matrices."""
    base = (odd[ZERO] @ even[ZERO]) & 1
    square = (base @ base) & 1
    cube = (square @ base) & 1
    assert np.array_equal((cube @ cube) & 1, cube)

    def linear_term(index):
        first = (odd[index] @ even[ZERO]) ^ (odd[ZERO] @ even[index])
        third = (first @ square) ^ (base @ first @ base) ^ (square @ first)
        return (third ^ (third @ cube) ^ (cube @ third)) & 1

    x = linear_term((0, 0, 1, 0))
    y = linear_term((0, 0, 0, 1))
    powers = [np.eye(SIZE, dtype=np.uint8)]
    for _ in range(7):
        powers.append((powers[-1] @ x) & 1)
    last = np.zeros_like(base)
    for k in range(8):
        last ^= powers[k] @ y @ powers[7-k]
    assert not (last & 1).any()


def reader():
    even, odd = digit_pair()
    step = multiply(odd, even)
    check_period(even, odd)

    @cache
    def power(n):
        if n == 1:
            return step
        half = power(n//2)
        result = multiply(half, half)
        return multiply(result, step) if n % 2 else result

    assert all(np.array_equal(power(48)[i], power(24)[i]) for i in SLOTS)

    def read(degree):
        assert degree >= 5 and degree % 2 == 1 and degree % 3
        if degree >= 49:
            degree = 49+(degree-49) % 48
        moments = moment_trace(even, power(degree//2))
        total = parity_table(moments, 0)
        minus = parity_table(moments, 1)
        return [a ^ b for a, b in zip(total, minus)], minus

    return read


def signed_divisor_check(degree):
    """Independent count by positive divisor pairs at signed Hasse traces."""
    q = 1 << degree
    limit = isqrt(4*q)
    classes = ((q+1) % 7, -(q+1) % 7)
    table = ([0]*8, [0]*8)
    tested = 0
    for z in range(-limit, limit+1):
        if z % 4 != 1 or z % 3 == 0 or z % 7 not in classes:
            continue
        n = 4*q-z*z
        count = sum(n % d == 0 for d in range(1, isqrt(n)+1, 2))
        table[classes.index(z % 7)][(z//4) % 8] ^= count & 1
        tested += 1
    return table, tested


def field_check(degree):
    """Count the retained traces directly via finite-field Kloosterman sums."""
    q = 1 << degree
    classes = ((q+1) % 7, -(q+1) % 7)
    table = ([0]*8, [0]*8)
    for z in field(degree, POLYS[degree]):
        if z % 7 in classes:
            table[classes.index(z % 7)][(z//4) % 8] ^= 1
    return table


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    ctx.threads = 1
    started = process_time()
    read = reader()
    record = read(DEGREE)
    assert record == ([0, 0, 1, 0, 0, 1, 0, 1], [0, 1, 1, 1, 0, 0, 1, 0])
    assert read(DEGREE+24) != record
    assert read(332_192_839) == ([0, 0, 1, 0, 0, 0, 1, 1], [0, 0, 1, 0, 1, 1, 1, 0])
    assert pow(2, DEGREE, 7) == 4
    print("Degree and signed trace classes modulo 32", DEGREE, list(range(1, 32, 4)))
    for sign, row in zip((1, -1), record):
        print("Class modulo 7, parities", 5*sign % 7, row)
    tested = fields = 0
    for d in (5, 7, 11, 13, 17, 19, 23):
        expected, count = signed_divisor_check(d)
        assert read(d) == expected
        tested += count
        if d in POLYS:
            assert field_check(d) == expected
            fields += 1
    print("Signed traces checked by divisor pairs, independent field tables", tested, fields)
    print("CPU seconds", round(process_time()-started, 3))
