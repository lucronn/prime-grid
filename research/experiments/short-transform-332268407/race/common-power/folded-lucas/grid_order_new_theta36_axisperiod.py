"""Single-period residue matching versus repeated prefix scans and direct proofs."""
from collections import Counter
from ctypes import CDLL, POINTER, c_int, c_uint8, c_uint32, c_uint64
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

import numpy as np
from flint import ctx, fmpz

from grid_order_new_theta36_axisprefix import search
from grid_order_new_theta36_axissparse import timed
from grid_order_new_theta36_line import coefficients
from grid_order_new_theta36_screenyield import prove


def compile_reader(folder):
    source = Path(__file__).with_suffix(".cpp")
    output = Path(folder)/"period.so"
    run(["rtk", "proxy", "clang++", "-std=c++17", "-O3", "-Wall", "-Wextra",
         "-Werror", "-shared", "-fPIC", str(source), "-o", str(output)], check=True)
    lib = CDLL(str(output))
    lib.period_prefix.argtypes = (c_uint64, c_uint64, c_uint32, POINTER(c_uint64))
    lib.period_prefix.restype = c_int
    lib.binary_prefix.argtypes = (c_uint64, c_uint64)
    lib.binary_prefix.restype = c_uint64
    lib.check_marks.argtypes = (c_uint64, c_uint64, c_uint32, POINTER(c_uint32), POINTER(c_uint8))
    lib.check_marks.restype = c_uint64
    return lib


def sweep(lib, start, stride, width):
    bits = (c_uint64*((width+63)//64))()
    if not lib.period_prefix(start, stride, width, bits):
        raise ValueError("Unsupported reduced progression")
    return bits


def compare(bits, marks):
    # Independent packed-prefix comparison including the last partial word.
    expected = np.bitwise_xor.accumulate(np.frombuffer(marks, dtype=np.uint8))
    expected = np.packbits(expected, bitorder="little")
    words = np.ctypeslib.as_array(bits).astype("<u8", copy=False)
    actual = words.view(np.uint8)[:len(expected)]
    assert np.array_equal(actual, expected)


def small(lib):
    limit = 1 << 16
    _, marked = coefficients(limit)
    lines = total = 0
    for d in range(1, 98):
        for start in range(d):
            for width in sorted({1, d, 63, 64, 65, 2*d+1, (limit-1-start)//d+1}):
                compare(sweep(lib, start, d, width), marked[start:start+d*width:d])
                total += width
                lines += 1
    print("Small progressions, nonempty prefixes", lines, total)


def benchmark(lib):
    q, width = 131_071, 22_500_000
    start, d = (q-1)//2+3*q, 7*q
    first, step = 24*start+13, 24*d
    assert fmpz(q).is_prime() and first+step*(width-1) < q**3
    rng = Random(1789)

    def locate(use_period):
        bits = sweep(lib, start, d, width) if use_period else None
        history = []

        def read(c, length):
            assert c == start and 1 <= length <= width
            if bits is None:
                bit = lib.binary_prefix(c+(length-1)*d, d)
            else:
                offset = length-1
                bit = (bits[offset//64] >> (offset%64)) & 1
            history.append((length, bit))
            return bit

        _, index = search([start], [width], 26, read, lambda c, n: range(n), rng, Counter())
        n = first + index*step
        assert prove(n, [q], 0, 2)
        return n, history

    def direct():
        for j in range(width):
            n = first + j*step
            if prove(n, [q], 0, 2):
                return n, j+1
        raise AssertionError("Expected a prime")

    (n, history), period_ms = timed(lambda: locate(True))
    (other, log), prior_ms = timed(lambda: locate(False))
    (sequential, attempts), direct_ms = timed(direct, 21)
    assert n == other == 226_582_736_017_597 and len(history) == 26 and history == log
    assert sequential == 737_667_589 and attempts == 34
    assert fmpz(n).is_prime() and fmpz(sequential).is_prime()
    print("Search results, attempts", n, len(history), sequential, attempts)
    print("Median CPU ms for periodic, repeated, direct", period_ms, prior_ms, direct_ms)
    print("Repeated/periodic and periodic/direct", prior_ms/period_ms, period_ms/direct_ms)

    counts = (c_uint32*2)()
    marks = (c_uint8*width)()
    lib.check_marks(first, step, width, counts, marks)
    assert tuple(counts) == (2_400_821, 2_609_775)
    compare(sweep(lib, start, d, width), marks)
    print("Independent sieve, primes, marks, all prefix matches", *counts, width)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    with TemporaryDirectory() as folder:
        reader = compile_reader(folder)
        small(reader)
        benchmark(reader)
