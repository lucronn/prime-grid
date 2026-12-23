"""Recover all folded bins through one primitive-character trace per depth."""

import ctypes as ct
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import fmpz

from grid_scalar_double import compile_native
from grid_sphere_hurwitz import blocks, closed_trace, root, rotations
from grid_sphere_hurwitzproof import NORMS, D, locate, noncube, split, witness
from grid_sphere_three import fold


def bind(folder):
    lib = ct.CDLL(
        compile_native(folder, "grid_sphere_hurwitzfield", "-shared", "-fPIC")
    )
    method = lib.field_trace
    words = np.ctypeslib.ndpointer(dtype=np.uint64, ndim=2, flags="C_CONTIGUOUS")
    method.argtypes = [ct.c_int, words, ct.c_int, words]
    method.restype = ct.c_int
    return method


def diagonal(depth):
    """Stream (T^i)[0,0] in the univariate basis, retaining 2n samples."""
    n = 3 ** (depth - 2)
    rows = blocks(depth)
    x = [0] * n
    x[0] = 1
    mask = (1 << (3 * n)) - 1
    width = 8 * ((2 * n + 63) // 64)
    data = bytearray()
    for _ in range(2 * n):
        high = x[0] >> (2 * n)
        value = x[0] ^ (high << (2 * n)) ^ (high << n) ^ high
        data.extend(value.to_bytes(width, "little"))
        y = [0] * n
        for src, dest, s in rows:
            y[dest] ^= x[src] << s
        x = [(v >> (3 * n)) ^ (v & mask) for v in y]
    return np.frombuffer(data, dtype=np.uint64).reshape(2 * n, -1)


def divide(n, num, den):
    """One field division by the extended Euclidean algorithm over F2."""
    modulus = (1 << (2 * n)) | (1 << n) | 1
    left, right = den, modulus
    a, b = num, 0
    while left != 1:
        assert left
        if left.bit_length() < right.bit_length():
            left, right = right, left
            a, b = b, a
        gap = left.bit_length() - right.bit_length()
        left ^= right << gap
        a ^= b << gap
    while a.bit_length() > 2 * n:
        a ^= modulus << (a.bit_length() - 1 - 2 * n)
    return a


def power(method, seq, degree):
    n = seq.shape[0] // 2
    assert 0 < degree < 2**31 and seq.shape == (2 * n, (2 * n + 63) // 64)
    out = np.zeros((2, seq.shape[1]), dtype=np.uint64)
    order = method(n, seq, degree, out)
    if order != n:
        raise ArithmeticError(f"Projected recurrence has degree {order}, need {n}")
    return divide(n, *(int.from_bytes(row.tobytes(), "little") for row in out))


def refine(parent, depth, degree, value):
    """Recover the difference between each child parity and its parent."""
    q = 3**depth
    n = q // 9
    # The extra untwisted trace is the forced constant-letter word.
    unit = fold(pow(1 + root(depth), degree, q), q)
    result = 0
    a = 1
    for j in range(3 * n):
        addr = fold(a, q)
        bit = (parent >> fold(a, q // 3)) & 1
        bit ^= int(addr == unit) ^ int(fold(a, q // 3) == fold(unit, q // 3))
        bit ^= ((value >> ((j + n) % (3 * n))) ^ (value >> ((j + 2 * n) % (3 * n)))) & 1
        result ^= bit << addr
        a = 4 * a % q
    assert a == 1
    return result


def run(method, depth, degree=D):
    parent = 2
    begin = process_time()
    for d in range(2, depth + 1):
        seq = diagonal(d)
        sampled = process_time()
        value = power(method, seq, degree)
        result = refine(parent, d, degree, value)
        projected = 0
        for j in range(1, 3**d // 2 + 1):
            projected ^= ((result >> j) & 1) << fold(j, 3 ** (d - 1))
        assert projected == parent
        print(
            "d, bins, ones, center, evaluation and cumulative CPU",
            d,
            3 ** (d - 1),
            result.bit_count(),
            (result >> 1) & 1,
            process_time() - sampled,
            process_time() - begin,
        )
        parent = result
    return parent


def example(histograms):
    """Find and prove one prime from the complete low-degree parity tables."""
    replies = []

    def read(group):
        modulus = 3**5 * group.step
        address = fold(1 + 2 * 3**5 * group.start, modulus)
        bit = (histograms[modulus] >> address) & 1
        replies.append((modulus, address, bit))
        return bit

    j = locate(5, read)
    assert j == 3
    candidate = 12 * 9**6 - (1 + 2 * 3**5 * j) ** 2
    p = next(ell for ell in NORMS if noncube(candidate, ell))
    assert split(6, 1, j, candidate, p)
    assert witness(candidate, p, 5)
    assert fmpz(candidate).is_prime()
    print("Reduced search, j, prime, seed norm", replies, j, candidate, p)


def controls(method):
    """Compare complete rows with independent ordinary, open-ended rotations."""
    histograms = labels = closed = 0
    levels = {d: diagonal(d) for d in range(2, 9)}
    rows = [(1, -1, 3)]
    for k in range(1, 12):
        rows = [p for point in rows for p in rotations(*point)]
        degree = 2 * k + 1
        parent = 2
        tables = {}
        for depth in range(2, min(7, degree) + 1):
            value = power(method, levels[depth], degree)
            parent = refine(parent, depth, degree, value)
            tables[3**depth] = parent
            expected = 0
            for t, _, _ in rows:
                expected ^= 1 << fold(t, 3**depth)
            assert parent == expected
            labels += 3 ** (depth - 1)
            histograms += 1
            if depth <= 4 and k <= 6:
                assert parent == closed_trace(depth, degree)
                closed += 1
        if k == 6:
            example(tables)
        if k == 11:
            value = power(method, levels[8], degree)
            parent = refine(parent, 8, degree, value)
            expected = 0
            for t, _, _ in rows:
                expected ^= 1 << fold(t, 3**8)
            assert parent == expected
            labels += 3**7
            histograms += 1
    print(
        "Complete reduced rows, bins and closed-word comparisons",
        histograms,
        labels,
        closed,
    )


if __name__ == "__main__":
    with TemporaryDirectory() as folder:
        field_method = bind(folder)
        start = process_time()
        controls(field_method)
        print("Control CPU", process_time() - start)
        histogram = run(field_method, 8)
        print("Full depth-eight histogram, low folded bin in low bit", hex(histogram))
