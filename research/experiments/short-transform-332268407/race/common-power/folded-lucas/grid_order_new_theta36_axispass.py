"""Verify and benchmark first-strike kernels on a single long progression."""
from ctypes import CDLL, c_size_t, c_uint, c_uint64
from math import gcd, prod
from pathlib import Path
from random import Random
from statistics import median
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time, process_time_ns

import numpy as np
from flint import ctx, fmpz

from grid_order_new_theta36_rowjump import prove, small_values
from grid_strip_holdout import small_primes


METHODS = ("rowjump", "inverse", "partial", "inverse4", "inverse8", "partial4", "partial8")
SAMPLE = 8192


def compile_kernel(folder):
    source = Path(__file__).with_suffix(".cpp")
    library = Path(folder)/"axispass.so"
    run(["c++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-fPIC", "-shared",
         str(source), "-o", str(library)], check=True)
    kernel = CDLL(str(library)).axispass
    inputs = np.ctypeslib.ndpointer(dtype=np.uint64, ndim=2, flags="C_CONTIGUOUS")
    outputs = np.ctypeslib.ndpointer(dtype=np.uint64, ndim=1, flags="C_CONTIGUOUS")
    kernel.argtypes = [c_uint, inputs, outputs, c_size_t, c_uint64]
    kernel.restype = None
    return kernel


def reference(p, a, b, length):
    if a == 0:
        return length if b else 0
    return min(length, (-b*pow(a, -1, p)) % p)


def top_prime(bits):
    p = (1 << bits)-1
    while not fmpz(p).is_prime():
        p -= 2
    return p


def check(kernel, records, length, direct=False):
    inputs = np.array(records, dtype=np.uint64)
    expected = []
    for p, a, b in records:
        index = reference(p, a, b, length)
        if direct:
            found = [i for i in range(length) if (a*i+b) % p == 0]
            assert found == list(range(index, length, p if a else 1))
            assert len(found) == len(list(small_values(length, p, a, b, 1)))
        expected.append(index)
    result = np.empty(len(records), dtype=np.uint64)
    for method in range(len(METHODS)):
        kernel(method, inputs, result, len(inputs), length)
        assert np.array_equal(result, expected), (method, length)
    return expected


def controls(kernel):
    records = [(p, a, b) for p in small_primes(31) for a in range(p) for b in range(p)]
    lengths = (1, 2, 7, 16, 31, 65)
    for length in lengths:
        check(kernel, records, length, direct=True)
    print("Exhaustive small cases", len(records)*len(lengths))
    wide = 0
    for bits in (31, 42, 50, 62):
        p = top_prime(bits)
        for length in (1, (1 << 27)+1, (1 << 42)-1, 1 << 42):
            records = [(p, 0, 0), (p, 0, 1), (p, 0, p-1)]
            for a in (1, 2, p//2, (p+1)//2, p-2, p-1, 7_654_321):
                for i in (0, 1, length//2, length-1, length, length+1, p-1):
                    records.append((p, a, -a*i % p))
            check(kernel, records, length)
            wide += len(records)
    print("Wide and zero-slope cases", wide)
    # Exercise nontrivial coefficients when the exact quotient is at a boundary.
    rng = Random(620_424)
    length = 1 << 42
    p = top_prime(62)
    planted = []
    for _ in range(1024):
        a = rng.randrange(1, p)
        for i in (0, rng.randrange(length), length-1, length, length+1, p-1):
            planted.append((p, a, (-i*a) % p))
    assert sum(i < length for i in check(kernel, planted, length)) == len(planted)//2
    print("Planted 62-bit trials", len(planted))


def progression(rng):
    q = (1 << 89)-1
    target = 1 << 261
    d = (target+q-1)//q
    z, v = rng.randrange(d), rng.randint(1, d >> 48)
    base = 1 + q*(d+z)
    step = q*v
    assert fmpz(q).is_prime() and target < base < base+(1 << 42)*step < 3*target < q**3
    return q, base, step


def reduced(kernel, q, base, step):
    length = 8192
    primes = list(small_primes(3001))
    records = [(p, step % p, base % p) for p in primes]
    first = check(kernel, records, length)
    live = bytearray([1])*length
    for (p, a, b), start in zip(records, first, strict=True):
        stride = p if a else 1
        for i in range(start, length, stride):
            live[i] = 0
    wheel = prod(primes)
    proven = 0
    for i, keep in enumerate(live):
        n = base+i*step
        assert keep == (gcd(n, wheel) == 1)
        if keep and fmpz(n).is_prime():
            assert any(prove(n, [q], 0, candidate) for candidate in (2, 3, 5))
            proven += 1
    print("Reduced labels, width, gcd, survivors, proofs",
          length, base.bit_length(), gcd(base, step), sum(live), proven)
    return sum(live), proven


def sample(rng, bits, base, step):
    primes = set()
    while len(primes) < SAMPLE:
        p = rng.randrange((1 << (bits-1))+1, 1 << bits, 2)
        if fmpz(p).is_prime():
            primes.add(p)
    return [(p, step % p, base % p) for p in sorted(primes)]


def benchmark(kernel, base, step):
    draws = Random(75_214)
    trials = Random(2_416)
    methods = list(range(len(METHODS)))
    print("T bits, prime bits, nonempty, incidences, median ns/prime", *METHODS, "speedups")
    for bits in (32, 42, 50, 62):
        records = sample(draws, bits, base, step)
        inputs = np.array(records, dtype=np.uint64)
        results = np.empty(len(records), dtype=np.uint64)
        for power in (28, 42):
            length = 1 << power
            expected = check(kernel, records, length)
            for (p, a, b), index in zip(records[:128], expected[:128], strict=True):
                touched = next(small_values(length, p, a, b, 1), None) is not None
                assert touched == (index < length)
            nonempty = sum(i < length for i in expected)
            incidences = sum(len(range(i, length, p if a else 1))
                             for (p, a, b), i in zip(records, expected, strict=True))
            samples = [[] for _ in methods]
            for _ in range(7):
                trials.shuffle(methods)
                for method in methods:
                    before = process_time_ns()
                    kernel(method, inputs, results, len(inputs), length)
                    elapsed = process_time_ns()-before
                    assert np.array_equal(results, expected)
                    samples[method].append(elapsed/len(inputs))
            times = [median(observations) for observations in samples]
            best = min(times[5:])
            print(power, bits, nonempty, incidences, *(round(t, 3) for t in times),
                  round(times[0]/best, 3), round(times[1]/best, 3), round(min(times[3:5])/best, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    started = process_time()
    with TemporaryDirectory() as folder:
        kernel = compile_kernel(folder)
        controls(kernel)
        rng = Random(918_232)
        blocked = progression(rng)
        assert reduced(kernel, *blocked) == (0, 0)
        q, base, step = progression(rng)
        assert reduced(kernel, q, base, step)[1] > 0
        benchmark(kernel, base, step)
    print("CPU seconds excluding compiler", round(process_time()-started, 3))
