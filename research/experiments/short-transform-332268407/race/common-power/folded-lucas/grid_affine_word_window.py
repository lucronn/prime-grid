"""Try four raw convolution diagonals before the terminal Proth square."""
from argparse import ArgumentParser
from collections import Counter
from ctypes import CDLL, c_int, c_size_t, c_uint64, c_void_p
from math import gcd
from pathlib import Path
from statistics import median
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import ctx, fmpz
from gmpy2 import powmod

import grid_affine_word_shifts as grid
import grid_affine_word_split as split
from grid_affine_word_orientation import digit_pair, matches_digits


def compile_window(directory):
    source = Path(__file__).with_suffix(".cpp")
    output = Path(directory)/"window.so"
    run(["rtk", "proxy", "clang++", "-std=c++17", "-Wall", "-Wextra", "-Werror",
         "-O3", "-fPIC", "-shared", str(source), "-o", str(output)], check=True)
    library = CDLL(str(output))
    library.square_window.argtypes = [c_size_t, c_int, c_size_t, c_void_p, c_void_p, c_void_p]
    library.square_window.restype = c_int
    return library.square_window


def coefficients(window, state, base, shift):
    if not (state.ndim == 1 and state.dtype == np.int32 and state.flags.c_contiguous
            and 8 <= base <= grid.MAX_BASE and 0 < shift <= len(state)//2):
        raise ValueError("Expected contiguous int32 digits and supported grid parameters")
    magnitudes, signs = (c_uint64*4)(), (c_int*4)()
    status = window(len(state), base, shift, state.ctypes.data, magnitudes, signs)
    if status:
        raise ArithmeticError(f"Window returned {status}")
    return [v*sign for v, sign in zip(magnitudes, signs, strict=True)]


def may_match(window, state, base, shift):
    """Only a rejection decides the result. Confirm a pass with a full terminal square."""
    size = len(state)
    raw = coefficients(window, state, base, shift)
    for index, digit in digit_pair(size, base, shift):
        if index < len(raw):
            raw[index] -= digit
    value, place = 0, 1
    for i, z in enumerate(raw):
        value += z*place
        place *= base << ((-i*shift) % size < shift)
    bound = (4*size*(base//2+3)**2+base)//(base-1)
    return min(value % place, -value % place) <= bound


def direct(state, shift):
    """Compute ordered pairs with ceiling exponents, independent of the native gaps."""
    size = len(state)
    x = state.tolist()
    e = [(i*shift+size-1)//size for i in range(2*size)]
    raw = [0]*4
    for i in range(4):
        for j, v in enumerate(x):
            k = (i-j) % size
            term = v*x[k] << (e[j]+e[k]-e[j+k])
            raw[i] += term if j+k < size else -term
    return raw


def boundary_controls(window):
    rng = np.random.default_rng(2310)
    count = 0
    for size in (64, 128, 256, 1024, 8192):
        for shift in sorted({32, size//2, 32*int(rng.integers(1, size//64+1))}):
            for base in (8, 40, 913408, grid.MAX_BASE):
                widths = np.array(grid.radices(size, base, shift), dtype=np.int32)
                limits = widths//2+3
                for state in (limits, -limits, rng.integers(-limits, limits+1, dtype=np.int32)):
                    state.flags.writeable = False
                    assert coefficients(window, state, base, shift) == direct(state, shift)
                    count += 1
                invalid = limits.copy()
                invalid[-1] += 1
                try:
                    coefficients(window, invalid, base, shift)
                except ArithmeticError:
                    pass
                else:
                    raise AssertionError("Out-of-range last digit accepted")
    print("Boundary and random direct comparisons", count)
    # This target contributes inside the window. Omitting its subtraction
    # would spuriously accept the all-zero prefix.
    assert digit_pair(256, 40, 128)[0] == (2, 40)
    assert not may_match(window, np.zeros(256, dtype=np.int32), 40, 128)


def balanced(residue, modulus, widths):
    if residue > modulus//2:
        residue -= modulus
    digits = np.empty(len(widths), dtype=np.int32)
    for i, radix in enumerate(widths):
        residue, r = divmod(residue, radix)
        if 2*r > radix:
            r -= radix
            residue += 1
        digits[i] = int(r)
    assert abs(residue) <= 1
    digits[0] -= int(residue)
    return digits


def reduced(window, library):
    counts = Counter()
    chains = steps = 0
    rows = [u << h for h in range(2, 12)
            for u in range(1, min(60, 2**h), 2) if u % 3 and (u << h) >= 8]
    for size, shift in ((64, 32), (128, 32), (128, 64)):
        for base in rows:
            n = (base**size << shift)+1
            exponent = (n-1)//(4*gcd(size, shift))
            assert exponent % 2 == 0
            prefix = powmod(3, exponent//2, n)
            widths = grid.radices(size, base, shift)
            digits = balanced(prefix, n, widths)
            assert grid.value(digits, widths) % n == prefix
            assert coefficients(window, digits, base, shift) == direct(digits, shift)
            possible = may_match(window, digits, base, shift)
            prime = bool(fmpz(n).is_prime())
            assert possible or not prime
            counts[prime, possible] += 1

            if possible or base in (40, 56):
                schedule = [3 if bit == "1" else 1 for bit in bin(exponent)[3:]]
                assert schedule[-1] == 1
                native = np.zeros(size, dtype=np.int32)
                native[0] = 3
                split.chain(library, native, base, shift, schedule[:-1])
                assert grid.value(native, widths) % n == prefix
                assert may_match(window, native, base, shift) == possible
                if prime:
                    print("Prime D, b, s, nonzero prefix digits",
                          size, base, shift, np.count_nonzero(native))
                chains += 1
                steps += len(schedule)
                digits = native

            grid.step(library.split_square, digits, base, shift, 1)
            assert grid.value(digits, widths) % n == prefix**2 % n
            assert matches_digits(digits, base, shift) == prime
    assert counts == {(True, True): 4, (False, False): 411, (False, True): 2}
    print("FLINT primality, possible match, count", sorted(counts.items()))
    print("Native chains and steps including confirmation", chains, steps)


def grid_row_controls(window):
    """Keep all 81 real bases and reduce only the transform size and shift."""
    counts = Counter()
    rows = sorted(grid.bases())
    for size in (64, 128, 256):
        for shift in range(32, size//2+1, 32):
            for base in rows:
                n = (base**size << shift)+1
                exponent = (n-1)//(4*gcd(size, shift))
                prefix = powmod(3, exponent//2, n)
                digits = balanced(prefix, n, grid.radices(size, base, shift))
                possible = may_match(window, digits, base, shift)
                target = sum(v*(base**i << ((i*shift+size-1)//size))
                             for i, v in digit_pair(size, base, shift))
                prime = bool(fmpz(n).is_prime())
                assert prime == (prefix**2 % n == target % n)
                assert possible or not prime
                counts[prime, possible] += 1
    assert counts == {(False, False): 565, (True, True): 2}
    print("Original row bases, FLINT primality, possible match, count", sorted(counts.items()))


def full_controls(window, library):
    size, base, shift = grid.SIZE, 913408, 32
    rng = np.random.default_rng(2310)
    digits = rng.integers(-base//2, base//2+1, size=size, dtype=np.int32)
    samples = []
    for _ in range(5):
        start = process_time()
        possible = may_match(window, digits, base, shift)
        samples.append(process_time()-start)
        assert not possible
    start = process_time()
    grid.step(library.split_square, digits, base, shift, 1)
    elapsed = process_time()-start
    assert not matches_digits(digits, base, shift)
    print("Full-size synthetic median window s, single square s, ratio",
          median(samples), elapsed, elapsed/median(samples))

    # No wrap, and the smallest index in the square is 6. A zero window
    # survives despite the complete square being different from the target.
    digits.fill(0)
    digits[3:size//2] = 1
    assert may_match(window, digits, base, shift)
    grid.step(library.split_square, digits, base, shift, 1)
    assert not matches_digits(digits, base, shift)
    print("Full-size deliberate false pass rejected by the final square")

    # The wrapped products at index 0 include all odd squares with weight two.
    base = grid.MAX_BASE
    high, low = base+3, base//2+3
    digits[::2], digits[1::2] = high, low
    expected = (2-size//2)*high**2-size*low**2
    assert expected < -(1 << 63)
    assert coefficients(window, digits, base, size//2)[0] == expected
    print("Full-size signed coefficient", expected)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="include all bases and full-size synthetic checks")
    args = parser.parse_args()
    ctx.threads = 1
    with TemporaryDirectory() as directory:
        window = compile_window(directory)
        library = split.compile_square(directory)
        boundary_controls(window)
        reduced(window, library)
        if args.full:
            grid_row_controls(window)
            full_controls(window, library)
