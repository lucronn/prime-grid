"""Contract the four 26-bit readings via sections of the divisor series."""

import ctypes
from math import gcd, isqrt
from random import Random
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import ctx

from grid_parallel_pelldiskmiddense import Q, dense_sweep
from grid_parallel_pelldiskmiddensecheck import literal
from grid_parallel_pelldiskmiddenseprobe import PREFIX, reducers
from grid_scalar_double import compile_native

CLASS_SIZE = PREFIX // 4


def setup(folder):
    path = compile_native(
        folder, "grid_parallel_pelldiskmiddensebinom", "-shared", "-fPIC"
    )
    lib = ctypes.CDLL(path)
    word = ctypes.c_uint32
    lib.contract.argtypes = [word, word, word, ctypes.POINTER(word)]
    lib.contract.restype = ctypes.c_uint64
    lib.exterior_check.argtypes = lib.contract.argtypes
    lib.exterior_check.restype = ctypes.c_uint64
    lib.progression.argtypes = [word, word, word]
    lib.progression.restype = word
    return lib


def direct(lib, q, length, bound):
    result = (ctypes.c_uint32 * 4)()
    begin = process_time()
    terms = lib.contract(q, length, bound, result)
    print(
        "q, labels, bound, pairs, CPU seconds, words",
        q,
        length,
        bound,
        terms,
        round(process_time() - begin, 5),
        *(f"{v:07x}" for v in result),
    )
    return tuple(result), terms


def progressions(lib):
    rng = Random(104)
    for _ in range(400):
        first = rng.randrange(1 << 23)
        count = rng.randrange(1, 8000)
        stride = rng.randrange(1, ((1 << 25) - first) // count, 2)
        answer = 0
        for i in range(count):
            answer ^= (1 << 25) | (first + stride * i)
        assert lib.progression(first, stride, count) == answer


def check_series(lib):
    """Check a rational section and Lucas's formula with a direct norm loop."""
    for q in (4, 8, 12):
        length = 320
        upper = 1 + ((1 + 30 * (length - 1)) << q)
        expected = [0] * 4
        for j in range(length):
            if literal(1 + ((1 + 30 * j) << q)):
                expected[j % 4] ^= (1 << 25) | (j // 4)
        words, _ = direct(lib, q, length, isqrt(upper))
        assert words == tuple(expected)
        # For a fixed orientation use exactly the divisors 1 modulo three.
        # In F2[Y], set X=1+Y and fold the first 80 powers of X.
        if q == 12:
            continue
        masks = [0] * 4
        for d in range(1, upper + 1, 6):
            if d % 5 == 0:
                continue
            root = (-(1 + pow(2, -q, d)) * pow(30, -1, d)) % d
            for j in range(root, length, d):
                masks[j % 4] ^= 1 << (j // 4)
        for g, mask in enumerate(masks):
            coeffs = 0
            for t in range(80):
                if mask >> t & 1:
                    row = 1
                    for i in range(7):
                        if t >> i & 1:
                            row ^= row << (1 << i)
                    coeffs ^= row
            word = ((coeffs & 1) << 25) + sum(
                ((coeffs >> (1 << i)) & 1) << i for i in range(7)
            )
            assert word == words[g]


def check_bound(lib):
    """Independently recompute truncated divisor contributions at prize depth."""
    length = 1024
    limit = 65536
    words = [0] * 4
    count = 0
    for d in range(1, limit + 1):
        if gcd(d, 30) != 1:
            continue
        qmod = pow(2, Q, d)
        start = (-(1 + qmod) * pow(30 * qmod, -1, d)) % d
        for j in range(start, length, d):
            words[j % 4] ^= (1 << 25) | (j // 4)
            count += 1
    assert direct(lib, Q, length, limit) == (tuple(words), count)


def full_width(folder, lib):
    sweep = compile_native(folder, "grid_parallel_pelldiskmiddense")
    reduced = reducers(folder)
    result = np.zeros(4, dtype=np.uint32)
    for q in (4, 8, 12, 16, 20):
        upper = 1 + ((1 + 30 * (PREFIX - 1)) << q)
        words, _ = direct(lib, q, PREFIX, isqrt(upper))
        mask = np.frombuffer(dense_sweep(sweep, q, PREFIX), dtype=np.uint8)
        result.fill(0)
        begin = process_time()
        reduced.prefix(mask, result, PREFIX)
        print("Reduction CPU seconds", round(process_time() - begin, 6))
        assert words == tuple(result.tolist())
        if isqrt(upper) > CLASS_SIZE:
            exterior, _ = direct(lib, q, PREFIX, CLASS_SIZE)
            changed = sum((a ^ b).bit_count() for a, b in zip(words, exterior))
            assert changed
            print("Bits changed by excluding the middle pairs", changed)
    words, terms = direct(lib, Q, PREFIX, CLASS_SIZE)
    check = (ctypes.c_uint32 * 4)()
    assert lib.exterior_check(Q, PREFIX, CLASS_SIZE, check) == terms
    assert tuple(check) == words
    print("Independent direct exterior check passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    with TemporaryDirectory() as folder:
        native = setup(folder)
        progressions(native)
        check_series(native)
        check_bound(native)
        full_width(folder, native)
