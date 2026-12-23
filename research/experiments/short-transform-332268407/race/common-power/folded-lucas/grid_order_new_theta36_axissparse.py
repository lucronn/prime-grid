"""Replay all sparse binary prefixes against the series, arithmetic marks and dense sweep."""
from collections import Counter
from ctypes import CDLL, POINTER, c_int, c_uint8, c_uint32, c_uint64
from itertools import accumulate
from math import gcd, isqrt
from operator import xor
from pathlib import Path
from random import Random
from statistics import median
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time_ns

from flint import ctx, fmpz

from grid_order_new_theta36_axisprefix import search
from grid_order_new_theta36_line import coefficients
from grid_order_new_theta36_screenyield import prove


def compile_reader(folder):
    source = Path(__file__).with_suffix(".cpp")
    output = Path(folder)/"sparse.so"
    run(["rtk", "proxy", "clang++", "-std=c++17", "-O3", "-Wall", "-Wextra",
         "-Werror", "-shared", "-fPIC", str(source), "-o", str(output)], check=True)
    kernel = CDLL(str(output))
    kernel.sparse_prefix.argtypes = (c_uint64, c_uint64, c_uint32, POINTER(c_uint8), POINTER(c_uint64))
    kernel.sparse_prefix.restype = c_int
    kernel.binary_prefix.argtypes = (c_uint64, c_uint64)
    kernel.binary_prefix.restype = c_uint64
    return kernel


def sweep(kernel, start, stride, width):
    prefixes = (c_uint8*(width+1))()
    counts = (c_uint64*4)()
    assert kernel.sparse_prefix(start, stride, width, prefixes, counts)
    assert counts[1] < 2*width
    return bytes(prefixes), tuple(counts)


def small(kernel):
    limit = 1 << 15
    _, marks = coefficients(limit)
    checked = groups = 0
    for stride in range(1, 66):
        for start in range(stride):
            for width in sorted({1, (stride+1)//2, stride}):
                bits, _ = sweep(kernel, start, stride, width)
                selected = marks[start:start+stride*width:stride]
                assert bits == bytes(accumulate(selected, xor, initial=0))
                checked += width
                groups += 1
    print("Small groups, nonempty prefixes checked", groups, checked)
    for start in (0, (13**3-13)//24, (37*23**2-13)//24):
        bits, counts = sweep(kernel, start, 1 << 54, 1)
        assert bits == bytes([0, marks[start]]) and counts[:2] == (1, 0)


def arithmetic(first, step, width):
    """Independently enumerate p*m^2 marks with even valuation of p in m."""
    assert first % 24 == 13 and step % 24 == 0 and gcd(first, step) == 1
    last = first+step*(width-1)
    primes = bytearray(int(fmpz(n).is_prime()) for n in range(first, last+1, step))
    marks = primes.copy()
    for m in range(5, isqrt(last//13)+1, 2):
        if gcd(m, step) != 1:
            continue
        index = -first*pow(step, -1, m*m) % (m*m)
        for i in range(index, width, m*m):
            p = (first+i*step)//(m*m)
            if not fmpz(p).is_prime():
                continue
            rest, exponent = m, 0
            while rest % p == 0:
                rest //= p
                exponent += 1
            if exponent % 2 == 0:
                assert not marks[i]
                marks[i] = 1
    return sum(primes), sum(marks), bytes(accumulate(marks, xor, initial=0))


def timed(fn, rounds=5):
    times = []
    for _ in range(rounds):
        before = process_time_ns()
        result = fn()
        times.append(process_time_ns()-before)
    return result, round(median(times)/1e6, 4)


def benchmark(kernel, q, multiplier, offset, width):
    start = (q-1)//2+q*offset
    stride = q*multiplier
    first, step = 24*start+13, 24*stride
    assert fmpz(q).is_prime() and first+step*(width-1) < q**3
    primes, marked, ref = arithmetic(first, step, width)
    (bits, counts), ms = timed(lambda: sweep(kernel, start, stride, width))
    assert bits == ref
    print("q, multiplier, offset, width, primes, marks, final bit",
          q, multiplier, offset, width, primes, marked, bits[-1])
    print("Slabs, peak events, total events, x visits, sweep ms", *counts, ms)

    def descent(sparse):
        log = []
        table = sweep(kernel, start, stride, width)[0] if sparse else None

        def read(c, h):
            assert c == start and 0 < h <= width
            bit = table[h] if sparse else kernel.binary_prefix(c+(h-1)*stride, stride)
            log.append((h, bit))
            return bit

        chosen = search([start], [width], 1+(width-1).bit_length(), read,
                        lambda c, h: range(h), Random(0), Counter())
        n = None if chosen is None else first+step*chosen[1]
        return log, n, n is not None and prove(n, [q], 0, 2)

    (log, n, certified), sparse_ms = timed(lambda: descent(True))
    assert all(ref[h] == bit for h, bit in log)
    dense_ms = "outside dense range"
    if stride <= 1 << 26:
        dense, dense_ms = timed(lambda: descent(False), 3)
        assert dense == (log, n, certified)
    if n is not None:
        assert certified == (bool(fmpz(n).is_prime()) and pow(2, (n-1)//q, n) != 1)

    def direct():
        for i in range(width):
            candidate = first+i*step
            if prove(candidate, [q], 0, 2):
                return i+1, candidate
        raise AssertionError("No direct proof")

    (attempts, prime), direct_ms = timed(direct, 21)
    assert fmpz(prime).is_prime()
    print("Reads, proposal, certified, direct attempts, direct prime", len(log), n,
          certified, attempts, prime)
    print("End-to-end median CPU ms, sparse / dense / direct", sparse_ms, dense_ms, direct_ms)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    with TemporaryDirectory() as folder:
        kernel = compile_reader(folder)
        small(kernel)
        benchmark(kernel, 131_071, 7, 3, 4096)
        benchmark(kernel, 131_071, 251, 137, 1024)
        benchmark(kernel, 524_287, 127, 91, 512)
        benchmark(kernel, 524_287, 9973, 4986, 8)
