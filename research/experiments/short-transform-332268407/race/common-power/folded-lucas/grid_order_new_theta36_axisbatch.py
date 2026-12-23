"""Check and time progression-clipped binary coefficients and prime controls."""
import ctypes as ct
from collections import Counter
from math import gcd, isqrt, prod
from pathlib import Path
from random import Random
from statistics import median
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time, process_time_ns

import flint.types.fmpz
import numpy as np
from flint import ctx, fmpz

from grid_order_new_theta36_axisfive import address_word, unranker
from grid_order_new_theta36_axisparity import decode, prove, series, tag
from grid_strip_holdout import small_primes


COMMON, MOVING, SIEVE, DIRECT, CORRECTED = range(5)


def build(folder):
    output = Path(folder)/"axisbatch.so"
    source = Path(__file__).with_suffix(".cpp")
    run(["rtk", "proxy", "clang++", "-std=c++17", "-O3", "-Wall", "-Wextra",
         "-fPIC", "-shared", str(source), "-o", str(output)], check=True)
    evaluate = ct.CDLL(str(output)).evaluate
    index = ct.c_uint32
    pointer = ct.c_void_p
    evaluate.argtypes = [ct.c_int64, ct.c_int64, index, ct.c_int, index, pointer,
                         pointer, pointer, index, pointer]
    evaluate.restype = ct.c_uint64
    if ct.sizeof(ct.c_ulong) != 8 or flint.__FLINT_VERSION__ != "3.6.0":
        raise RuntimeError("Expected the FLINT 3.6.0 64-bit word ABI")
    prime = ct.CDLL(flint.types.fmpz.__file__).n_is_prime
    prime.argtypes = [ct.c_ulong]
    prime.restype = ct.c_int

    def measure(line, indices, weights, modes, rounds=1, screen=0):
        indices = np.ascontiguousarray(indices, dtype=np.uint32)
        weights = np.ascontiguousarray(weights, dtype=np.uint64)
        assert indices.shape == weights.shape == (len(indices),)
        if screen:
            numbers = line[0]+line[1]*indices.astype(np.uint64)
            assert np.all(np.gcd(numbers, prod(small_primes(screen))) == 1)
        bits = {mode: np.empty(len(indices), dtype=np.uint8) for mode in modes}
        times = {mode: [] for mode in modes}
        words = {}
        args = {mode: (*line, mode, screen, prime, indices.ctypes.data, weights.ctypes.data,
                       len(indices), bits[mode].ctypes.data) for mode in modes}
        rng = Random(332_192_810)
        for _ in range(rounds):
            for mode in rng.sample(modes, len(modes)):
                start = process_time_ns()
                word = evaluate(*args[mode])
                times[mode].append(process_time_ns()-start)
                assert word < 1 << 50 and words.setdefault(mode, word) == word
        for mode in modes:
            assert words[mode] == np.bitwise_xor.reduce(weights[bits[mode] != 0])
        for mode in (SIEVE, CORRECTED):
            if mode in modes:
                assert np.array_equal(bits[mode], bits[DIRECT])
        return bits, words, [median(times[m])/1000 for m in modes]

    return measure


def small_checks(measure):
    """Include even starts, composite strides, ties at both endpoints and repeats."""
    rng = Random(1_166_089)
    checked = 0
    for first in range(2, 66):
        for step in (1, 2, 3, 4, 6, 11, 15, 37):
            length = rng.randrange(1, 64)
            line = first, step, length
            positions = list(range(length))+[0, length-1]
            weights = [rng.getrandbits(50) for _ in positions]
            bits, _, _ = measure(line, positions, weights, (COMMON, MOVING))
            for k, expected in enumerate(series(first, first+step*(length-1))):
                assert list(bits[k]) == [(expected >> (first+step*i)) & 1 for i in positions]
            checked += len(positions)
    print("Small positions checked in both modes", checked)

    for step in (1, 2, 3, 5, 7, 67):
        positions = np.arange(65_536, dtype=np.uint32)
        measure((step+1, step, len(positions)), positions, positions, (SIEVE, DIRECT, CORRECTED))
    print("Prime masks checked from step+1", len(positions)*6)

    counts = Counter()
    q = 67
    weights = [tag(j, 25) for j in range(1, 8)]
    for _ in range(128):
        first = q*rng.randrange(980, 1956)+1
        line = first, q, 30
        size, address = unranker(first, q, (2, 3, 5))
        seed = [rng.getrandbits(96) for _ in range(51)]
        indices = [address(address_word(seed, w) % size) for w in weights]
        bits, words, _ = measure(line, indices, weights, range(5))
        marks = [j for j, b in enumerate(bits[COMMON], 1) if b]
        answer = decode(words[COMMON], len(indices), 25)
        counts["repeats"] += len(indices)-len(set(indices))
        if len(marks) <= 2:
            assert answer == marks
            counts["within capacity"] += 1
        if answer:
            n = first+q*indices[answer[0]-1]
            base = rng.randrange(1, n)
            passed = prove(n, [q], 0, base)
            assert passed == (bool(fmpz(n).is_prime()) and pow(base, (n-1)//q, n) != 1)
            counts["proof attempts"] += 1
            counts["certified"] += passed
    print("Small 50-bit draws", dict(counts))


def independent_check(measure):
    """Reconstruct a 32-bit line from prime and square multiples, then the cutoff strip."""
    step, length = 1627, 30_030
    first = 1+step*((1 << 31)//step)
    last = first+step*(length-1)
    positions = np.arange(length, dtype=np.uint32)
    weights = np.random.default_rng(9901).integers(1 << 50, size=length, dtype=np.uint64)
    bits, _, _ = measure((first, step, length), positions, weights, range(5))
    prime = np.array([int(fmpz(first+step*i).is_prime()) for i in range(length)], dtype=np.uint8)
    assert np.array_equal(bits[DIRECT], prime) and np.array_equal(bits[SIEVE], prime)
    expected = prime.copy()
    for m in range(3, isqrt(last//3)+1, 2):
        if gcd(step, m) != 1:
            continue
        start = -first*pow(step, -1, m*m) % (m*m)
        for i in range(start, length, m*m):
            p = (first+step*i)//(m*m)
            if p % 2 == 0 or not fmpz(p).is_prime():
                continue
            rest, exponent = m, 0
            while rest % p == 0:
                rest //= p
                exponent += 1
            expected[i] = exponent % 2 == 0
    nonsquare = np.array([isqrt(n)**2 != n for n in range(first, last+1, step)])
    assert np.array_equal(bits[MOVING][nonsquare], expected[nonsquare])
    extra = int(expected.sum()-prime.sum())
    for y in range((isqrt((first-1)//2)+1) | 1, isqrt((last-1)//2)+1, 2):
        for x in range(2*y+1, isqrt(last+2*y*y)+1, 2):
            index, remainder = divmod(x*x-2*y*y-first, step)
            if remainder == 0:
                expected[index] ^= 1
    assert np.array_equal(bits[COMMON][nonsquare], expected[nonsquare])
    print("32-bit nonsquares, primes, extra marks, cutoff flips, primes lost",
          int(nonsquare.sum()), int(prime.sum()), extra,
          int((bits[COMMON] ^ bits[MOVING]).sum()), int((prime & (1-bits[COMMON])).sum()))


def benchmark(measure):
    """Exclude the same CRT, repeated-address reduction and tag setup in every mode."""
    rng = Random(39_102_017)
    wheel = tuple(small_primes(17))
    length = prod(wheel)
    sizes = (128, 8192, 65536)
    tags = np.array([tag(j, 25) for j in range(1, max(sizes)+1)], dtype=np.uint64)
    seed = [rng.getrandbits(96) for _ in range(51)]
    ranks = [address_word(seed, int(w)) for w in tags]
    print("Start power, stride, occurrences, distinct, primes, extras, flips, missed, "
          "microseconds (common, moving, sieve, FLINT, corrected)")
    for power, step in ((26, 1), (26, 809), (31, 1627), (35, 4099), (39, 10331)):
        first = 1+step*((1 << power)//step)
        line = first, step, length
        assert step == 1 or (fmpz(step).is_prime() and first+step*(length-1) < step**3)
        size, address = unranker(first, step, wheel)
        indices = np.array([address(r % size) for r in ranks], dtype=np.uint32)
        for count in sizes:
            distinct, lookup = np.unique(indices[:count], return_inverse=True)
            weights = np.zeros(len(distinct), dtype=np.uint64)
            np.bitwise_xor.at(weights, lookup, tags[:count])
            bits, words, us = measure(line, distinct, weights, range(5), 5, 17)
            assert np.all(bits[MOVING] >= bits[DIRECT])
            for m in range(5):
                assert words[m] == np.bitwise_xor.reduce(tags[:count][bits[m][lookup] != 0])
            print(power, step, count, len(distinct), int(bits[DIRECT].sum()),
                  int((bits[MOVING] ^ bits[DIRECT]).sum()),
                  int((bits[COMMON] ^ bits[MOVING]).sum()),
                  int((bits[DIRECT] & (1-bits[COMMON])).sum()),
                  *(round(t, 1) for t in us))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    started = process_time()
    with TemporaryDirectory() as folder:
        measure = build(folder)
        small_checks(measure)
        independent_check(measure)
        benchmark(measure)
    print("Python process CPU seconds", round(process_time()-started, 3))
