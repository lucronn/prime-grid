"""Test the byte at T+b using independent theta and divisor calculations."""
from ctypes import CDLL, c_uint64
from hashlib import sha256
from math import gcd, isqrt
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import numpy as np
from flint import ctx, fmpz, nmod_poly

from grid_circle_certified import verify
from grid_radial_jacobi64 import score
from grid_radial_smooth import ROWS, WIDTH, marked, offsets, wheel
from grid_radial_smooth_screen import MASK, MASK_HASH
from grid_radial_theta_batch import timed

SOURCE = r"""
#include <algorithm>
#include <cstdint>
using Word = std::uint64_t;
using Byte = std::uint8_t;

extern "C" void window(Word center, Word length, Word root, Byte* result) {
    std::fill(result, result+length, 0);
    for (Word d = 1; d <= root; ++d) {
        Word e = std::max(d, center/d+1);
        for (Word m = e*d; m <= center+length; m += d, ++e) {
            // Pair divisors of m, counting the square root only once.
            Word term = (d % 4 ? d : 0);
            if (e != d && e % 4) term += e;
            result[m-center-1] += Byte(term);
        }
    }
}
"""


def compile_kernel(directory):
    path = Path(directory)/"window.dylib"
    run(["c++", "-O3", "-Wall", "-Wextra", "-Werror", "-std=c++17",
         "-shared", "-fPIC", "-x", "c++", "-", "-o", str(path)],
        input=SOURCE.encode(), check=True)
    kernel = CDLL(str(path)).window
    array = np.ctypeslib.ndpointer(dtype=np.uint8, ndim=1, flags="C_CONTIGUOUS")
    kernel.argtypes = [c_uint64, c_uint64, c_uint64, array]
    kernel.restype = None

    def evaluate(center, length):
        assert 0 <= center < center+length < 2**62
        result = np.empty(length, dtype=np.uint8)
        kernel(center, length, isqrt(center+length), result)
        return result
    return evaluate


def polynomial(window):
    """Expand (theta^4 - 1)/8 over the integers before reducing mod 256."""
    limit = 65_536
    positive = [0]*(limit+1)
    for i in range(1, isqrt(limit)+1):
        positive[i*i] = 1
    u = nmod_poly(positive, 256)
    square = (u*u).truncate(limit+1)
    polynomial = (u+3*square+4*u*square+2*square*square).truncate(limit+1)
    raw = np.fromiter((int(polynomial[i]) for i in range(1, limit+1)), np.uint8)
    assert np.array_equal(raw, window(0, limit))
    for first, last in ((3, 79), (7_200, 19_873), (60_000, limit)):
        assert np.array_equal(raw[first:last], window(first, last-first))
    # A square and a prime times a square illustrate the two composite cases.
    assert not marked(raw[17**2-1], 0)
    n = 29*17**2
    assert n == 1+419*20 and marked(raw[n-1], 0) and not fmpz(n).is_prime()
    assert all(not verify(n, (419,), base) for base in range(2, 20))
    print("Positive polynomial coefficients, composite mark", limit, n)


def benchmark(window):
    q = 10_007
    small_wheel = 4*360_360
    b, loss = offsets([(2, 8), (3, 9), (5, 5), (7, 7), (11, 11), (13, 13)])
    assert set(loss.tolist()) == set(range(7))
    rows, labels, addresses = [], [], []
    for k in (19, 23, 29, 31, 37, 41, 43, 47):
        center = q*small_wheel*k
        assert center+1 < q**3
        selected = []
        for offset, tag in zip(b.tolist(), loss.tolist(), strict=True):
            n = 1+center//offset
            assert n % 4 == 1 and n % q == 1 and offset*n == center+offset
            if gcd(n, 2*3*5*7*11*13) != 1:
                continue
            sigma = int(fmpz(offset//(offset & -offset)).divisor_sigma(1))
            assert sigma % (2 << tag) == 1 << tag
            labels.append(n)
            addresses.append((center, offset))
            selected.append((offset, tag))
        rows.append((center, selected))

    def read():
        output = []
        for center, selection in rows:
            coefficients = window(center, selection[-1][0])
            output.extend(marked(coefficients[b-1], tag) for b, tag in selection)
        return output

    def read_selected():
        # n is odd. The coefficient at n itself equals sigma(n) mod 256.
        return [marked(window(n-1, 1)[0], 0) for n in labels]

    assert len(set(labels)) == len(labels)
    hits, elapsed = timed(read)
    individual, single_ms = timed(read_selected)
    assert individual == hits
    primes, direct = timed(lambda: [bool(fmpz(n).is_prime()) for n in labels])
    assert hits == [int(fmpz(n).divisor_sigma(1)) % 4 == 2 for n in labels]
    proof = [hit and any(verify(n, (q,), a) for a in range(2, 10))
             for n, hit in zip(labels, hits, strict=True)]
    assert proof == primes
    assert (len(labels), sum(primes), sum(hits)) == (810, 212, 213)
    # Check the secondary score on every mark via the integer Jacobi formula.
    # These prescribed primes are regression inputs. The bound uses fresh fields.
    for r in (9254879577621143581, 10740434988257483807):
        assert fmpz(r).is_prime()
        for (center, b), hit, prime in zip(addresses, hits, primes, strict=True):
            if hit:
                index = fmpz(center+b)
                odd = index//(index & -index)
                coefficient = (8 if index == odd else 24)*int(odd.divisor_sigma(1))
                assert (score(center, b, coefficient, r) == 0) == prime
    print("Rows, terms, distinct labels, primes, composite marks",
          len(rows), len(labels), len(set(labels)), sum(primes), sum(hits)-sum(primes))
    print("Window bytes, maximum center, kernel and direct ms",
          sum(items[-1][0] for _, items in rows), rows[-1][0], elapsed, direct)
    shared = sum(isqrt(center+items[-1][0]) for center, items in rows)
    separate = sum(isqrt(n) for n in labels)
    print("Shared and separate outer iterations, separate ms", shared, separate, single_ms)


def saved_work():
    """Bound the number of iterations for separate one-byte reads on each saved row."""
    raw = MASK.read_bytes()
    assert sha256(raw).hexdigest() == MASK_HASH
    keep = np.unpackbits(np.frombuffer(raw, dtype=np.uint8), bitorder="little").astype(bool)
    squares = np.arange(1, isqrt(WIDTH)+1, dtype=np.uint32)**2
    scale = 1 << 24
    cursor = 0
    weights = []
    first = []
    for side, rows in enumerate(ROWS):
        _, powers = wheel(side)
        b, _ = offsets(powers)
        # Round each 1/sqrt(b) down twice, using integer arithmetic.
        roots = np.searchsorted(squares, b) + 1
        assert np.all((roots-1)**2 < b) and np.all(b <= roots**2)
        lower = scale // roots
        for _ in range(rows):
            row = keep[cursor:cursor+len(b)]
            cursor += len(b)
            live = b[row]
            assert 0 < len(live) <= 37_487
            first.append(int(live[0]))
            weights.append(int(lower[row].sum()))
    assert cursor == keep.size and keep.sum() == 7_843_124
    assert len(first) == 230 and max(first) == 15 and first.count(1) == 62
    assert min(weights)*1000 > 58_455*scale
    print("Saved rows, dense and separate bytes, min scaled weight, scale",
          len(first), len(first)*WIDTH, int(keep.sum()), min(weights), scale)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    with TemporaryDirectory() as directory:
        evaluate = compile_kernel(directory)
        polynomial(evaluate)
        benchmark(evaluate)
    if MASK.is_file():
        saved_work()
