"""Paired coefficient prepass on the one-axis prime sieve A + t B."""
import ctypes
from pathlib import Path
from random import Random
from statistics import median
from subprocess import run
from sys import argv
from tempfile import TemporaryDirectory

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import mpz

from grid_strip_holdout import small_primes

METHODS = ("individual", "exact", "scaled", "forest")


def compile_reducer(folder):
    library = Path(folder)/"axisreduce.dylib"
    run(["rtk", "proxy", "clang++", "-std=c++17", "-O3", "-Wall", "-Wextra",
         "-dynamiclib", "-isystem", "/opt/homebrew/opt/gmp/include", "-L/opt/homebrew/opt/gmp/lib",
         str(Path(__file__).with_suffix(".cpp")), "-lgmpxx", "-lgmp", "-o", str(library)],
        check=True)
    native = ctypes.CDLL(str(library)).reduce_pair
    vector = np.ctypeslib.ndpointer(dtype=np.uint64, ndim=1, flags="C_CONTIGUOUS")
    native.argtypes = [ctypes.c_int, ctypes.c_char_p, ctypes.c_size_t,
                       ctypes.c_char_p, ctypes.c_size_t, vector, ctypes.c_size_t, vector]
    native.restype = ctypes.c_double

    def reduce(method, a, b, primes):
        assert 0 < len(primes) <= 2**28 and primes.min() > 1
        assert primes[-1] == primes.max() and a >= 0 and b >= 0
        a = a.to_bytes((a.bit_length()+7)//8, "little")
        b = b.to_bytes((b.bit_length()+7)//8, "little")
        out = np.empty(2*len(primes), dtype=np.uint64)
        seconds = native(method, a, len(a), b, len(b), primes, len(primes), out)
        return seconds, out.reshape(2, -1)

    return reduce


def trial_primes(bits, count):
    """Consecutive primes near a large cutoff, with the survivors proved by FLINT."""
    stop = 1 << bits
    start = stop - count*bits
    live = np.ones(stop-start, dtype=bool)
    for p in small_primes(4096):
        live[-start % p::p] = False
    values = [p for p in (start+np.flatnonzero(live)).tolist() if fmpz(p).is_prime()]
    assert len(values) >= count
    return np.array(values[-count:], dtype=np.uint64)


def coefficients(bits):
    rng = Random(bits)
    width = bits//3
    q = mpz(rng.getrandbits(width)) | (1 << (width-1)) | 1
    d = ((mpz(1) << bits)+q-1)//q
    start = rng.randrange(int(d))
    step = rng.randrange(1, int(d >> 48)+1)
    return 1+q*(d+start), q*step


def check(reduce):
    primes = np.array(list(small_primes(1600)), dtype=np.uint64)
    primorial = mpz(1)
    for p in primes.tolist():
        primorial *= p
    for a, b in [(0, 1), (0, 0), (6, 18), (primorial, primorial-1),
                 (primorial+1, primorial*primorial), coefficients(2048)]:
        direct = [[int(x % p) for p in primes.tolist()] for x in (a, b)]
        for method in range(len(METHODS)):
            assert reduce(method, a, b, primes)[1].tolist() == direct
    print("Checked moduli per control", len(primes))
    for endpoint in (230_220_000, 230_300_000):
        x = arb(endpoint)
        relative = arb("0.05")/x.log()**2
        if endpoint == 230_220_000:
            assert x*(1+relative)/arb(2).log() < 332_192_757
        else:
            assert x*(1-relative)/arb(2).log() > 332_192_812


def time_pair(reduce, bits, primes):
    a, b = coefficients(bits)
    methods = list(range(len(METHODS)))
    times = {method: [] for method in methods}
    expected = None
    for k in range(3):
        for method in methods[k:]+methods[:k]:
            seconds, residues = reduce(method, a, b, primes)
            times[method].append(seconds)
            if expected is None:
                expected = residues
            assert np.array_equal(residues, expected)
    for i in range(0, len(primes), 997):
        p = int(primes[i])
        assert [int(a % p), int(b % p)] == expected[:, i].tolist()
    width = int(primes[-1]).bit_length()
    # Bernoulli's inequality places the product above half this power of two.
    assert 2*len(primes)*((1 << width)-int(primes[0])) < (1 << width)
    print("A bits, p bits, count, product/A bit ratio, median ms",
          a.bit_length(), width, len(primes), round(width*len(primes)/a.bit_length(), 3),
          {METHODS[m]: round(1000*median(times[m]), 3) for m in methods})


def full_coefficients(shrink=48):
    """Bit-size control. Multiplication by the synthetic q uses a shift."""
    n, k = 332_192_810, 110_948_863
    assert 2*k < n < 3*k and 0 <= shrink <= n-k
    rng = Random(100)
    d = (mpz(1) << (n-k))+(mpz(1) << (n-2*k))+1
    x = d+mpz.from_bytes(rng.randbytes((n-k)//8), "little")
    a = 1+(x << k)-x
    v = 1+mpz.from_bytes(rng.randbytes((n-k-shrink)//8), "little")
    b = (v << k)-v
    return a, b


def full_width(reduce, primes):
    a, b = full_coefficients()
    print("Full coefficient widths", a.bit_length(), b.bit_length())
    small = primes[-32_768:]
    individual, direct = reduce(0, a, b, small[:64])
    exact, reference = reduce(1, a, b, small)
    scaled, projected = reduce(2, a, b, small)
    same_size, shared = reduce(3, a, b, small)
    assert np.array_equal(reference[:, :64], direct)
    assert np.array_equal(reference, projected)
    assert np.array_equal(reference, shared)
    print("Forest seconds on identical small block", round(same_size, 5))
    forest, paired = reduce(3, a, b, primes)
    assert np.array_equal(paired[:, -len(small):], reference)
    for i in range(0, len(primes)-len(small), 8191):
        p = int(primes[i])
        assert paired[:, i].tolist() == [int(a % p), int(b % p)]
    samples = (individual, exact, scaled, forest)
    counts = (64, len(small), len(small), len(primes))
    for method, seconds, count in zip(METHODS, samples, counts, strict=True):
        print(method, count, "seconds, us per pair, relative rate", round(seconds, 5),
              round(seconds*1e6/count, 3), round(count*individual/(64*seconds), 2))
    per_prime = forest/len(primes)
    for bits in (40, 42, 44, 45, 46, 48, 50):
        estimate = float((arb(2)**bits).li())
        print("Depth, li estimate, CPU days at forest rate", bits,
              round(estimate), round(per_prime*estimate/86_400, 3))
    lower, upper = 28, 60
    for _ in range(24):
        middle = (lower+upper)/2
        if float((arb(2)**middle).li())*per_prime < 365*86_400:
            lower = middle
        else:
            upper = middle
    print("Depth in bits at one CPU-year", round(lower, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    with TemporaryDirectory() as folder:
        reduce = compile_reducer(folder)
        check(reduce)
        primes = trial_primes(50, 131_072 if "--full" in argv else 32_768)
        for bits in (8192, 65_536, 1_048_576):
            time_pair(reduce, bits, primes[-32_768:])
        if "--full" in argv:
            full_width(reduce, primes)
