"""Check fused radix-64 Proth squares and compare the two native kernels."""
from argparse import ArgumentParser
from ctypes import CDLL, c_int, c_size_t, c_void_p
from math import gcd
from pathlib import Path
from statistics import median
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time_ns

import numpy as np
from flint import ctx, fmpz
from gmpy2 import mpz

import grid_affine_word_shifts as grid


def compile_square(directory):
    source = Path(__file__).with_suffix(".cpp")
    output = Path(directory)/"radix64.so"
    run(["rtk", "proxy", "clang++", "-std=c++17", "-Wall", "-Wextra", "-Werror",
         "-Wno-unused-function", "-O3", "-fPIC", "-shared", str(source), "-o", str(output)],
        check=True)
    library = CDLL(str(output))
    library.radix64_square.argtypes = [c_size_t, c_int, c_size_t, c_int, c_void_p]
    library.radix64_square.restype = c_int
    return library


def arithmetic():
    """Verify the exact root identities and operation counts for the target geometry."""
    n, field = grid.SIZE, grid.FIELD
    assert n == 64**4 and fmpz(field).is_prime()
    gamma = (pow(2, 24, field)+pow(2, -24, field)) % field
    root = pow(grid.ROOT_TWO, 32, field)
    assert gamma**2 % field == 2
    assert pow(root, n//64, field) == gamma
    assert pow(root, n//32, field) == 2
    assert pow(root, 3*n, field) == field-1
    assert pow(root, 2*n, field) != 1

    # At each stage, for each k the shift-only indices solve c(k)*a = 0 mod m.
    middle = 0
    for stride in (64, 4096):
        m = n//(64*stride)
        middle += stride*sum(m-gcd(6*k, m) for k in range(64))
    # For odd q exactly one residue class k modulo 64 has 128 | 3-q+6k.
    # Among the remaining 63, v2(3-q+6k) = j occurs 64/2^j times.
    m = n//64
    extrema = []
    for q in (2, 3):
        outer = sum(m-gcd(3-q+6*k, m) for k in range(64))
        skipped = 64 if q == 2 else m+6*64
        assert outer == n-skipped
        extrema.append(n+2*(outer+middle))
    setup = n//32-1
    print("Baseline, fewest, most general field multiplies, root table fill",
          53*n, min(extrema), max(extrema), setup)
    print("Maximum per digit including table fill, multiply ratio",
          (max(extrema)+setup)/n, (53*n)/(max(extrema)+setup))
    print("Extra table bytes, full forward and inverse twiddle bytes",
          8*(n//32), 16*(n+n//64+n//4096))


def controls(reference, kernel):
    rng = np.random.default_rng(2310)
    checks = digits = 0
    for bits in range(6, 14):
        n = 1 << bits
        shifts = {0, 32, 64, 96, n//2, n//2-32, 32*int(rng.integers(1, n//64+1))}
        for shift in sorted(s for s in shifts if s <= n//2):
            for base in (40, 913408, grid.MAX_BASE):
                widths = grid.radices(n, base, shift)
                limits = np.array(widths, dtype=np.int32)//2+3
                modulus = (mpz(base)**n << shift)+1
                for original in (limits, rng.integers(-limits, limits+1, dtype=np.int32)):
                    before = grid.value(original, widths)
                    for multiplier in (1, 3):
                        x, y = original.copy(), original.copy()
                        lifts = grid.step(kernel, x, base, shift, multiplier)
                        assert lifts == grid.step(reference, y, base, shift, multiplier)
                        assert np.array_equal(x, y)
                        assert (grid.value(x, widths)-multiplier*before**2) % modulus == 0
                        assert (np.abs(x) <= limits).all()
                        checks += 1
                        digits += n
    print("Native and independent GMP squares, digits", checks, digits)


def decisions(kernel):
    """Run complete reduced chains, checking every state and the final prime decision."""
    labels = [(64, 32, b) for b in (40, 56, 1408, 1792)]
    labels += [(128, s, b) for s in (32, 64) for b in (40, 1984)]
    steps = primes = 0
    for size, shift, base in labels:
        widths = grid.radices(size, base, shift)
        n = (mpz(base)**size << shift)+1
        assert n % 12 == 5 and base//(base & -base) < (base & -base)
        state = np.zeros(size, dtype=np.int32)
        state[0] = 3
        ordinary = mpz(3)
        for bit in bin((n-1)//2)[3:]:
            multiplier = 3 if bit == "1" else 1
            grid.step(kernel, state, base, shift, multiplier)
            ordinary = ordinary**2*multiplier % n
            assert grid.value(state, widths) % n == ordinary
            steps += 1
        prime = bool(fmpz(int(n)).is_prime())
        assert prime == (ordinary == n-1)
        primes += prime
    assert 0 < primes < len(labels)
    print("Reduced complete tests, primes, checked steps", len(labels), primes, steps)


def benchmark(reference, kernel):
    rng = np.random.default_rng(607)
    base = 913408
    for n in (4096, 262144):
        for shift in (32, n//2):
            samples = [[], []]
            for trial in range(8):
                original = rng.integers(-base//2, base//2+1, size=n, dtype=np.int32)
                states = [original.copy(), original.copy()]
                order = (0, 1) if trial % 2 == 0 else (1, 0)
                for index in order:
                    fn = (reference, kernel)[index]
                    start = process_time_ns()
                    grid.step(fn, states[index], base, shift, 3)
                    elapsed = process_time_ns()-start
                    if trial:
                        samples[index].append(elapsed)
                assert np.array_equal(*states)
            old, new = map(median, samples)
            print("Size, shift, reference and radix64 ns/digit, ratio",
                  n, shift, round(old/n, 3), round(new/n, 3), round(old/new, 4))


def full_checks(reference, kernel):
    from grid_affine_word_orbits import screened

    rows, flags = screened()
    base, shift = 913408, 32
    assert flags[rows.index(base), shift//grid.STEP-1]
    grid.full(kernel, rows, flags)
    del flags
    rng = np.random.default_rng(2310)
    x = rng.integers(-base//2, base//2, size=grid.SIZE, dtype=np.int32)
    y = x.copy()
    start = process_time_ns()
    old_lifts = grid.step(reference, x, base, shift, 3)
    middle = process_time_ns()
    new_lifts = grid.step(kernel, y, base, shift, 3)
    finish = process_time_ns()
    assert np.array_equal(x, y) and old_lifts == new_lifts
    print("Full random base, shift, lifts, reference and radix64 CPU seconds", base, shift,
          new_lifts, (middle-start)/1e9, (finish-middle)/1e9)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="verify two target-size squares")
    args = parser.parse_args()
    ctx.threads = 1
    ctx.prec = 192
    arithmetic()
    with TemporaryDirectory() as directory:
        baseline = grid.compile_square(directory).shift_square
        optimized = compile_square(directory).radix64_square
        controls(baseline, optimized)
        decisions(optimized)
        benchmark(baseline, optimized)
        if args.full:
            full_checks(baseline, optimized)
