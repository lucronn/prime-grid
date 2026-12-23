"""Check a streaming prime-grid address generator with FLINT and mixed-radix CRT."""
import ctypes
from contextlib import contextmanager
from hashlib import sha256
from math import gcd, prod
from pathlib import Path
from random import Random
from statistics import median
from subprocess import run
from sys import argv
from tempfile import TemporaryDirectory
from time import process_time, process_time_ns

import numpy as np
from flint import ctx, fmpz_mod_poly_ctx

from grid_strip_holdout import small_primes


PRIMES = tuple(small_primes(37))
WHEEL = prod(PRIMES)
LIMIT = 1 << 25
ORIGIN = (pow(2, 332_192_810, WHEEL)+1) % WHEEL
STEP = (pow(2, 332_192_737, WHEEL)-1) % WHEEL
RING = fmpz_mod_poly_ctx(2)
X = RING.gen()
MODULUS = X**25 + X**3 + 1
FULL_DIGEST = "5c141893cac6fc64fcaec72f6df856470cd875e86bfe64f76a086948c9425f40"


def compile_stream(folder):
    output = Path(folder)/"axisstream.so"
    source = Path(__file__).with_suffix(".cpp")
    run(["rtk", "proxy", "clang++", "-std=c++17", "-O3", "-Wall", "-Wextra",
         "-fPIC", "-shared", str(source), "-o", str(output)], check=True)
    lib = ctypes.CDLL(str(output))
    seeds = np.ctypeslib.ndpointer(dtype=np.uint32, ndim=1, shape=(153,), flags="C_CONTIGUOUS")
    addresses = np.ctypeslib.ndpointer(dtype=np.uint64, ndim=1, flags="C_CONTIGUOUS,WRITEABLE")
    pointer = ctypes.c_void_p
    word = ctypes.c_uint64
    index = ctypes.c_uint32
    lib.open_stream.argtypes = [word, word, seeds]
    lib.open_stream.restype = pointer
    lib.close_stream.argtypes = [pointer]
    lib.close_stream.restype = None
    lib.stream_size.argtypes = [pointer]
    lib.stream_size.restype = word
    lib.stream_fill.argtypes = [pointer, index, index, addresses, ctypes.c_int]
    lib.stream_fill.restype = ctypes.c_int
    return lib


def pack(words):
    if len(words) != 51 or any(w < 0 or w >= 1 << 96 for w in words):
        raise ValueError("Expected 51 unsigned 96-bit words")
    return np.array([(w >> k) & 0xffff_ffff for w in words for k in (0, 32, 64)],
                    dtype=np.uint32)


def population(a, b):
    return prod(p if b % p == 0 else p-1 for p in PRIMES)


@contextmanager
def generator(lib, a, b, words):
    handle = lib.open_stream(a % WHEEL, b % WHEEL, pack(words))
    if not handle:
        raise ValueError("Invalid coefficients or allocation failure")
    try:
        assert lib.stream_size(handle) == population(a, b)

        def fill(first, output, direct=False):
            if not 1 <= first < LIMIT or len(output) > LIMIT-first:
                raise ValueError("Address range outside 1 through 2^25-1")
            if not lib.stream_fill(handle, first, len(output), output, direct):
                raise ValueError("Address generator rejected the range")

        yield fill
    finally:
        lib.close_stream(handle)


def cube(j):
    polynomial = RING([(j >> bit) & 1 for bit in range(25)])
    cubed = pow(polynomial, 3, MODULUS)
    return sum(int(cubed[i]) << i for i in range(cubed.degree()+1))


def expected(a, b, words, j):
    """Independent reference. Lift the CRT solution one prime at a time."""
    selector = j | (cube(j) << 25)
    rank = words[0]
    for k in range(50):
        if selector >> k & 1:
            rank ^= words[k+1]
    rank %= population(a, b)
    value, period = 0, 1
    for p in PRIMES:
        allowed = [i for i in range(p) if (a+i*b) % p]
        rank, digit = divmod(rank, len(allowed))
        offset = (allowed[digit]-value)*pow(period, -1, p) % p
        value += period*offset
        period *= p
    assert not rank and 0 <= value < WHEEL and gcd(a+b*value, WHEEL) == 1
    return value


def controls(lib):
    assert WHEEL == 7_420_738_134_810 and MODULUS.is_irreducible()
    assert population(ORIGIN, STEP) == 1_103_619_686_400
    rng = Random(908_372)
    random_words = [rng.getrandbits(96) for _ in range(51)]
    powers = [1 << k for k in range(25)]
    schemes = [
        (1, 0, [0]*26+powers),
        (1, WHEEL, [0]+powers+[0]*25),
        (0, 1, random_words),
        (1, 1, random_words),
        (1, prod(PRIMES[::2]), random_words),
        (1, prod(PRIMES[1::2]), random_words),
        (ORIGIN, STEP, random_words),
    ]
    sample_count = boundaries = 0
    for a, b, words in schemes:
        with generator(lib, a, b, words) as fill:
            starts = [1, 255, 257, 65_523, (1 << 24)-4, LIMIT-263]
            starts += [rng.randrange(1, LIMIT-263) for _ in range(8)]
            for start in starts:
                output = np.empty(263, dtype=np.uint64)
                direct = np.empty_like(output)
                fill(start, output)
                fill(start, direct, True)
                assert np.array_equal(output, direct)
                for k in (0, 1, 2, 4, 12, 13, 127, 254, 255, 256, 262):
                    assert output[k] == expected(a, b, words, start+k)
                    sample_count += 1

        size = population(a, b)
        largest = (1 << 96)-1
        multiple = largest//size*size
        for value in (0, 1, size-1, size, size+1, multiple-1, multiple, multiple+1, largest):
            fixed = [value]+[0]*50
            with generator(lib, a, b, fixed) as fill:
                output = np.empty(1, dtype=np.uint64)
                fill(1025, output)
                assert output[0] == expected(a, b, fixed, 1025)
                boundaries += 1
    for p in PRIMES:
        assert not lib.open_stream(p, p, pack(random_words))
    print("FLINT samples, rank boundaries, invalid coefficient pairs",
          sample_count, boundaries, len(PRIMES))


def benchmark(fill):
    """Compare both paths on identical input ranges without retaining an entire stream."""
    count = 1 << 18
    direct = np.empty(count, dtype=np.uint64)
    fast = np.empty_like(direct)
    observations = [[], []]
    for repetition in range(3):
        start = 1+repetition*8_000_000
        for method in (repetition % 2, 1-repetition % 2):
            before = process_time_ns()
            fill(start, direct if method else fast, method)
            observations[method].append((process_time_ns()-before)/count)
        assert np.array_equal(fast, direct)
    speed, base = [median(values) for values in observations]
    print("Compared, fast and direct ns/address, speed ratio",
          3*count, round(speed, 4), round(base, 4), round(base/speed, 3))
    if speed*(LIMIT-1) > 4e9:
        raise RuntimeError("Full run projects above four CPU seconds")
    return base


def stream_check(fill, words):
    block = np.empty(1 << 16, dtype=np.uint64)
    digest = sha256()
    rng = Random(512_717)
    samples = sorted({1, LIMIT-1, *(rng.randrange(1, LIMIT) for _ in range(2048))})
    checked = time_ns = count = total = 0
    started = process_time_ns()
    for start in range(1, LIMIT, len(block)):
        current = block[:min(LIMIT-start, len(block))]
        before = process_time_ns()
        fill(start, current)
        time_ns += process_time_ns()-before
        count += len(current)
        assert int(current.max()) < WHEEL
        total += int(current.sum(dtype=np.uint64))
        digest.update(current.astype("<u8", copy=False))
        while checked < len(samples) and samples[checked] < start+len(current):
            j = samples[checked]
            assert current[j-start] == expected(ORIGIN, STEP, words, j)
            checked += 1
    elapsed = process_time_ns()-started
    assert len(block)*WHEEL < 2**64
    assert count == LIMIT-1 and checked == len(samples)
    assert total == 124_504_313_273_369_562_174 and digest.hexdigest() == FULL_DIGEST
    print("Origin, step, allowed", ORIGIN, STEP, population(ORIGIN, STEP))
    print("Count, checked samples, sum, SHA-256", count, checked, total, digest.hexdigest())
    print("Generation seconds, ns/address, total with checks in seconds",
          round(time_ns/1e9, 6), round(time_ns/count, 5), round(elapsed/1e9, 6))


def exhaustive(lib, fill, words):
    """Cross-check the full baseline, including every type of zero-slope support."""
    from grid_order_new_theta36_axisfive import address_word, tag, unranker

    rng = Random(37_051)
    probe = np.empty(1, dtype=np.uint64)
    for mask in range(1 << len(PRIMES)):
        step = prod(p for i, p in enumerate(PRIMES) if (mask >> i) & 1)
        j = rng.randrange(1, LIMIT)
        with generator(lib, 1, step, words) as variant:
            variant(j, probe)
            assert probe[0] == expected(1, step, words, j)
    size, unrank = unranker(ORIGIN, STEP, PRIMES)
    assert size == population(ORIGIN, STEP)
    block = np.empty(1 << 16, dtype=np.uint64)
    digest = sha256()
    samples = 0
    for j in range(1, LIMIT, len(block)):
        current = block[:min(LIMIT-j, len(block))]
        fill(j, current, True)
        digest.update(current.astype("<u8", copy=False))
        for k in (0, len(current)-1, rng.randrange(len(current))):
            assert current[k] == unrank(address_word(words, tag(j+k, 25)))
            samples += 1
    assert digest.hexdigest() == FULL_DIGEST
    print("Stride supports, independent sampler checks, direct SHA-256",
          1 << len(PRIMES), samples, digest.hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    started = process_time()
    with TemporaryDirectory() as folder:
        lib = compile_stream(folder)
        controls(lib)
        rng = Random(72_525_037)
        seed = [rng.getrandbits(96) for _ in range(51)]
        with generator(lib, ORIGIN, STEP, seed) as fill:
            baseline_ns = benchmark(fill)
            stream_check(fill, seed)
            if "--verify-all" in argv:
                if baseline_ns*(LIMIT-1) > 4e9:
                    raise RuntimeError("Direct replay projects above four CPU seconds")
                exhaustive(lib, fill, seed)
    print("CPU seconds excluding compiler", round(process_time()-started, 3))
