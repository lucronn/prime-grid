"""Verify the split weighted transform, including exact dense checks at the prize size."""
from argparse import ArgumentParser
from ctypes import CDLL, c_int, c_size_t, c_void_p
from pathlib import Path
from statistics import median
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time_ns

import numpy as np
from flint import ctx, fmpz
from gmpy2 import mpz

import grid_affine_word_radix64 as radix64
import grid_affine_word_shifts as grid


def compile_square(directory):
    source = Path(__file__).with_suffix(".cpp")
    output = Path(directory)/"split.so"
    run(["rtk", "proxy", "clang++", "-std=c++17", "-Wall", "-Wextra", "-Werror",
         "-Wno-unused-function", "-O3", "-fPIC", "-shared", str(source), "-o", str(output)],
        check=True)
    library = CDLL(str(output))
    library.split_square.argtypes = [c_size_t, c_int, c_size_t, c_int, c_void_p]
    library.split_chain.argtypes = [c_size_t, c_int, c_size_t, c_void_p, c_size_t, c_void_p]
    library.split_square.restype = library.split_chain.restype = c_int
    return library


def chain(library, state, base, shift, schedule):
    if not (state.dtype == np.int32 and state.ndim == 1 and state.flags.c_contiguous
            and state.flags.writeable):
        raise ValueError("Use a writable contiguous int32 digit vector")
    steps = bytes(schedule)
    result = library.split_chain(len(state), base, shift, steps, len(steps), state.ctypes.data)
    if result < 0:
        raise ArithmeticError(f"Chain returned {result}")
    return result


def check_schedule(library, reference):
    for base, shift in ((40, 32), (56, 32), (1408, 32), (1792, 32), (1984, 64)):
        n = 128 if shift == 64 else 64
        widths = grid.radices(n, base, shift)
        modulus = (mpz(base)**n << shift)+1
        exponent = (modulus-1)//2
        schedule = [3 if bit == "1" else 1 for bit in bin(exponent)[3:]]
        digits = np.zeros(n, dtype=np.int32)
        digits[0] = 3
        chain(library, digits, base, shift, schedule)
        residue = grid.value(digits, widths) % modulus
        assert residue == pow(mpz(3), exponent, modulus)
        assert (residue == modulus-1) == bool(fmpz(int(modulus)).is_prime())

    # Errors in the last operation or the last input digit must leave state intact.
    for ops, last in (([3, 1, 7], 0), ([], 0), ([1], 4000)):
        digits = np.zeros(64, dtype=np.int32)
        digits[0], digits[-1] = 3, last
        original = digits.copy()
        try:
            chain(library, digits, 40, 32, ops)
        except ArithmeticError:
            assert np.array_equal(digits, original)
        else:
            raise AssertionError("Accepted invalid schedule or digits")

    rng = np.random.default_rng(2310)
    for bits in range(6, 19):
        n = 1 << bits
        base = (8, 40, 913408, grid.MAX_BASE)[bits % 4]
        shift = 32*int(rng.integers(0, n//64+1))
        x = rng.integers(-base//2, base//2+1, size=n, dtype=np.int32)
        y = x.copy()
        ops = [1, 3, 1, 3]
        for multiplier in ops:
            lifts = grid.step(reference, x, base, shift, multiplier)
        assert chain(library, y, base, shift, ops) == lifts
        assert np.array_equal(x, y)
    print("Proth schedules, rejection controls, mixed-length four-step chains", 5, 3, 13)


def blocks(n, base, shift):
    """Use ordinary ceiling differences to check the native radix schedule."""
    block = 1 << 17
    for start in range(0, n, block):
        indices = np.arange(start, min(start+block, n)+1, dtype=np.int64)
        e = (shift*indices+n-1)//n
        widths = base << np.diff(e)
        yield start, indices, e, widths


def rational_input(n, base, shift, divisor):
    """Construct dense X with divisor*X congruent to a small known integer."""
    assert fmpz(divisor).is_prime() and base % divisor and divisor < base
    inverse_base = np.array([pow(base, -i, divisor) for i in range(divisor-1)])
    inverse_two = np.array([pow(2, -i, divisor) for i in range(divisor-1)])
    state = np.empty(n, dtype=np.int32)
    previous = 1
    for start, indices, e, widths in blocks(n, base, shift):
        h = inverse_base[indices % (divisor-1)]*inverse_two[e % (divisor-1)] % divisor
        h[h > divisor//2] -= divisor
        assert h[0] == previous
        previous = int(h[-1])
        digits, remainder = np.divmod(widths*h[1:]-h[:-1], divisor)
        assert not remainder.any() and (np.abs(digits) <= widths//2).all()
        state[start:start+len(widths)] = digits
    assert previous != -1
    return state, -previous-1


def verify_rational(state, base, shift, denominator, numerator):
    """Exhibit the exact telescoping carries for denominator*Y - numerator."""
    n = len(state)
    assert 0 < denominator < base and abs(numerator) < 1 << 50
    expected = None
    for start, _, _, widths in blocks(n, base, shift):
        digits = state[start:start+len(widths)].astype(np.int64)
        assert (np.abs(digits) <= widths//2+3).all()
        residual = digits*denominator
        if not start:
            residual[0] -= numerator
        carries = (residual+widths//2)//widths
        if not start:
            first = int(residual[0]-widths[0]*carries[0])
        else:
            assert residual[0]+expected == widths[0]*carries[0]
        assert (residual[1:]+carries[:-1] == widths[1:]*carries[1:]).all()
        expected = int(carries[-1])
    assert first == expected


def exact_chain(library, n, base, shift, divisor, ops):
    inputs, numerator = rational_input(n, base, shift, divisor)
    denominator = divisor
    for multiplier in ops:
        numerator = multiplier*numerator**2
        denominator **= 2
    start = process_time_ns()
    lifts = chain(library, inputs, base, shift, ops)
    elapsed = (process_time_ns()-start)/1e9
    verify_rational(inputs, base, shift, denominator, numerator)
    print("Verified dense steps, size, base, shift, lifts at end, CPU s",
          len(ops), n, base, shift, lifts, elapsed)


def compare(reference, kernel, n, base, shift, trials):
    rng = np.random.default_rng(2310)
    samples = [[], []]
    for trial in range(trials):
        x = rng.integers(-base//2, base//2, size=n, dtype=np.int32)
        states = (x, x.copy())
        lifts = [0, 0]
        for index in ((1, 0) if trial % 2 else (0, 1)):
            start = process_time_ns()
            lifts[index] = grid.step((reference, kernel)[index], states[index], base, shift, 3)
            samples[index].append((process_time_ns()-start)/1e9)
        assert lifts[0] == lifts[1] and np.array_equal(*states)
    old, new = map(median, samples)
    print("Length, base, shift, trials, old and new CPU s, ratio", n, base, shift,
          trials, old, new, round(old/new, 4))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="include prize-size checks and timing")
    args = parser.parse_args()
    ctx.prec = 192
    ctx.threads = 1
    with TemporaryDirectory() as directory:
        baseline = radix64.compile_square(directory).radix64_square
        library = compile_square(directory)
        kernel = library.split_square
        radix64.controls(baseline, kernel)
        radix64.decisions(kernel)
        check_schedule(library, baseline)
        exact_chain(library, 8192, 913408, 160, 23, [3, 1])
        for shift in (32, 1 << 17):
            compare(baseline, kernel, 1 << 18, 913408, shift, 7)
        if args.full:
            grid.full(kernel, [1046528], [[True]])
            exact_chain(library, grid.SIZE, 923648, 16*218818, 23, [3, 1])
            exact_chain(library, grid.SIZE, 913408, 32, 659, [3])
            compare(baseline, kernel, grid.SIZE, 913408, 32, 2)
            compare(baseline, kernel, grid.SIZE, 923648, 16*218818, 2)
