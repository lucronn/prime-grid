"""Exact Delta^5 parities and square corrections on arbitrary 63-bit index lists."""
from ctypes import CDLL, c_uint64
from math import isqrt
from pathlib import Path
from random import Random
from statistics import median
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time_ns

from flint import ctx, fmpz
import numpy as np


SOURCE = r"""#include <algorithm>
#include <cstdint>
#include <vector>
using Word = std::uint64_t;
using Byte = std::uint8_t;

extern "C" void triangle(Word low, Word high, Word i, Byte* flags) {
    std::fill(flags, flags+(high-low+1), 0);
    // The smallest usable i decreases monotonically with the offset y.
    Word first = i*(i+1)/2;
    for (Word y = 0, j = 1; y <= high; y += 4*j, ++j) {
        while (i && first-i+y >= low) {
            first -= i;
            --i;
        }
        Word k = i;
        for (Word h = first+y; h <= high; h += ++k)
            flags[h-low] ^= 1;
    }
}

inline void remove_hits(Word low, Word high, Word h, Word step, Byte* flags) {
    if (h < low) h += ((low-h+step-1)/step)*step;
    for (; h <= high; h += step) flags[h-low] = 0;
}

extern "C" void clear_squares(Word low, Word high, Byte* flags) {
    // Every odd square is 1 mod 8. Its cofactor must be 5 mod 8.
    for (Word d = 3; 5*d*d <= 8*high+5; d += 2)
        remove_hits(low, high, 5*(d*d-1)/8, d*d, flags);
}

extern "C" void sieve(Word low, Word high, Word limit, Byte* flags) {
    std::fill(flags, flags+(high-low+1), 1);
    std::vector<Byte> composite(limit+1, 0);
    for (Word p = 3; p <= limit; p += 2) {
        if (composite[p]) continue;
        for (Word i = p*p; i <= limit; i += 2*p) composite[i] = 1;
        // The first multiple that is 5 mod 8 and at least p^2 is p(p+4).
        remove_hits(low, high, (p*(p+4)-5)/8, p, flags);
    }
}
"""


def kernels():
    with TemporaryDirectory() as temp:
        name = Path(temp)/"theta.so"
        run(["rtk", "proxy", "clang++", "-O3", "-std=c++17", "-shared", "-fPIC",
             "-x", "c++", "-", "-o", str(name)], input=SOURCE.encode(), check=True)
        lib = CDLL(str(name))
    flags = np.ctypeslib.ndpointer(dtype=np.uint8, ndim=1, flags="C_CONTIGUOUS")
    lib.triangle.argtypes = lib.sieve.argtypes = [c_uint64, c_uint64, c_uint64, flags]
    lib.clear_squares.argtypes = [c_uint64, c_uint64, flags]
    lib.triangle.restype = lib.clear_squares.restype = lib.sieve.restype = None
    return lib


def window(lib, low, high, method):
    """Return one byte for each index n=5+8h, low <= h <= high."""
    if not 0 <= low <= high < 2**60:
        raise ValueError("Expected a nonempty 60-bit h interval")
    flags = np.empty(high-low+1, dtype=np.uint8)
    if method == "sieve":
        lib.sieve(low, high, isqrt(8*high+5), flags)
    elif method in ("parity", "exact"):
        lib.triangle(low, high, isqrt(2*high)+1, flags)
        if method == "exact":
            lib.clear_squares(low, high, flags)
    else:
        raise ValueError(method)
    return flags


def batch(lib, labels, method="parity"):
    """Group labels in bounded windows. Return flags in input order, including repeats."""
    labels = np.asarray(labels)
    if labels.ndim != 1:
        raise ValueError("Expected a one-dimensional list")
    if not len(labels):
        return np.empty(0, dtype=np.uint8)
    if (labels.dtype.kind not in "iu" or int(labels.max()) >= 2**63
            or int(labels.min()) < 5 or (labels % 8 != 5).any()):
        raise ValueError("Expected positive 63-bit integers equal to 5 modulo 8")
    points = labels.astype(np.int64, copy=False)//8
    order = np.argsort(points)
    ordered = points[order]
    flags = np.empty(len(points), dtype=np.uint8)
    i = 0
    while i < len(points):
        low = int(ordered[i])
        j = int(ordered.searchsorted(low+(1 << 20)))
        block = window(lib, low, int(ordered[j-1]), method)
        flags[order[i:j]] = block[ordered[i:j]-low]
        i = j
    return flags


def packed(high):
    """One carry-free FLINT integer product for the prefix through high."""
    js = np.arange(isqrt(2*high)+1, dtype=np.int64)
    triangular = js*(js+1)//2
    left = triangular[triangular <= high]
    right = 4*triangular[triangular <= high//4]
    width = (len(right).bit_length()+7)//8

    def encode(indices):
        lanes = np.zeros((high+1, width), dtype=np.uint8)
        lanes[indices, 0] = 1
        return fmpz(int.from_bytes(lanes.tobytes(), "little"))

    data = int(encode(left)*encode(right)).to_bytes((2*high+1)*width, "little")
    return np.frombuffer(data, dtype=np.uint8)[:(high+1)*width:width] & 1


def independent(n):
    parity = 0
    for y in range(1, isqrt((n-1)//4)+1, 2):
        square = n-4*y*y
        parity ^= isqrt(square)**2 == square
    return parity


def check(lib):
    rng = Random(859919)
    labels = [5, 13, 21, 45, 125, 3125, 45, 5]
    labels += [8*rng.randrange(2**12)+5 for _ in range(1024)]
    labels += [8*rng.randrange(2**25, 2**25+4096)+5 for _ in range(32)]
    rng.shuffle(labels)
    assert len(batch(lib, [])) == 0
    assert batch(lib, [5, 45, 125, 3125]).tolist() == [1, 1, 0, 1]
    raw = batch(lib, labels)
    exact = batch(lib, labels, "exact")
    assert np.array_equal(raw, [independent(n) for n in labels])
    assert np.array_equal(exact, [fmpz(n).is_prime() for n in labels])
    assert np.array_equal(exact, batch(lib, labels, "sieve"))
    for label in (0, 1, -3, 2**63+5, 5.5):
        try:
            batch(lib, [label])
        except ValueError:
            continue
        raise AssertionError(label)
    # Right-lane counts go from 255 to 256 at high=130560.
    for high in (0, 1, 2, 3, 4, 40, 4096, 130559, 130560):
        assert np.array_equal(window(lib, 0, high, "parity"), packed(high))
    print("Shuffled labels, raw, primes", len(labels), int(raw.sum()), int(exact.sum()))


def timed(fn, repeats=5, passes=1):
    results = []
    for _ in range(repeats):
        start = process_time_ns()
        for _ in range(passes):
            value = fn()
        results.append((process_time_ns()-start)/(1e6*passes))
    return value, round(median(results), 5)


def benchmark(lib, low, width):
    high = low+width-1
    passes = max(1, (1 << 21)//width) if low == 0 else 1
    raw, parity_ms = timed(lambda: window(lib, low, high, "parity"), passes=passes)
    exact, exact_ms = timed(lambda: window(lib, low, high, "exact"), passes=passes)
    sieved, sieve_ms = timed(lambda: window(lib, low, high, "sieve"), passes=passes)
    assert np.array_equal(exact, sieved) and np.all(raw >= exact)
    labels = range(8*low+5, 8*high+6, 8)
    direct, direct_ms = timed(lambda: [fmpz(n).is_prime() for n in labels], 3)
    assert np.array_equal(exact, direct)
    packed_ms = count_ms = None
    if low == 0:
        product, packed_ms = timed(lambda: packed(high), 3)
        assert np.array_equal(product, raw)
    if width <= 4096 and low == 0:
        counts, count_ms = timed(lambda: [independent(n) for n in labels], 3)
        assert np.array_equal(counts, raw)
    print("Window", low, width, int(raw.sum()), int(exact.sum()),
          "CPU ms parity exact sieve FLINT-prime packed direct-count",
          parity_ms, exact_ms, sieve_ms, direct_ms, packed_ms, count_ms)


def sparse(lib):
    rng = Random(573)
    for size in (256, 4096, 65536):
        labels = rng.sample(range(5, 8*(1 << 20), 8), size)
        exact, exact_ms = timed(lambda: batch(lib, labels, "exact"))
        direct, direct_ms = timed(lambda: [fmpz(n).is_prime() for n in labels])
        assert np.array_equal(exact, direct)
        print("Random list, primes, CPU ms exact FLINT-prime",
              size, int(exact.sum()), exact_ms, direct_ms)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    compiled = kernels()
    check(compiled)
    for start, width in ((0, 4096), (0, 65536), (0, 1 << 20),
                         (1 << 32, 65536), (1 << 42, 65536)):
        benchmark(compiled, start, width)
    sparse(compiled)
