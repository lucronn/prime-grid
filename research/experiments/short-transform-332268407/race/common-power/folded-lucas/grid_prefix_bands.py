"""Test an exact forward-difference sweep of two shared Proth power prefixes."""
from ctypes import CDLL, c_int, c_size_t, c_uint16
from math import lcm
from pathlib import Path
from subprocess import run
from sys import argv
from tempfile import TemporaryDirectory
from time import process_time

from flint import fmpz
import numpy as np

from proth_binary_interval import COUNT, POWER, odd_lcm, offset
from proth_interval_nodes import interval

PRECISION = 112
WORD = 1 << 16
LAYERS = 32


def compile_kernel(folder):
    path = Path(folder) / "bands.dylib"
    source = Path(__file__).with_suffix(".cpp")
    run(["rtk", "proxy", "clang++", "-std=c++17", "-Wall", "-Wextra", "-O3",
         "-dynamiclib", str(source), "-o", str(path)], check=True)
    project = CDLL(str(path)).project
    project.argtypes = [np.ctypeslib.ndpointer(dtype=np.uint64, ndim=1),
                        c_size_t, c_uint16, c_int,
                        np.ctypeslib.ndpointer(dtype=np.uint16, ndim=1)]
    project.restype = c_size_t
    return project


def split_power(x, y, degree, count):
    """Keep all base-Y digits for full recovery and short heads for projection."""
    # The exact omitted quotient term has magnitude below one fixed-point unit.
    size = x.bit_length() + PRECISION + (degree + 1)*offset(count-1).bit_length()
    assert size < (degree + 1)*(y.bit_length() - 1)
    assert y % (1 << (62*degree)) == 0
    digits = []
    coefficients = []
    q = x
    for i in range(1, degree+1):
        q, digit = divmod(q, y)
        digits.append(digit)
        # For floor(2^112 X / Y^i), only the top fractional digit matters
        # if the interval below does not cross a rounding boundary.
        shift = max(0, y.bit_length() - 256)
        numerator, denominator = int(digit >> shift), int(y >> shift)
        lo = (numerator << PRECISION) // (denominator + 1)
        hi = ((numerator + 1) << PRECISION) // denominator
        assert lo == hi
        low = int(q % (1 << (16 + 62*i)))
        coefficients.append((low << PRECISION) + lo)
    assert 0 < q < y
    digits.append(q)
    return digits, coefficients


def recover(digits, a, t, n):
    """Evaluate g^degree X at Y = -a/g mod n and undo the dyadic scale."""
    value = digits[-1]
    for i, digit in enumerate(reversed(digits[:-1]), 1):
        value = (digit << (2*t*i)) - a*value
    shift = 2*t*(len(digits)-1)
    correction = value % (1 << shift)
    return ((value - correction*n) >> shift) % n


def packed(coefficients, t):
    words = np.zeros(6, dtype=np.uint64)
    for i, value in enumerate(coefficients, 1):
        term = value >> (2*t*i)
        if i % 2 == 0:
            term = -term - 1
        words[2*i-2] = term % (1 << 64)
        words[2*i-1] = (term >> 64) % (1 << 64)
    return words


def sweep(project, y, count, exponent, degree, x, samples):
    start = process_time()
    digits, coefficients = split_power(x, y, degree, count)
    setup = process_time()-start
    low = pow(3, exponent, WORD)
    assert int(x % WORD) == low
    words = np.empty(count, dtype=np.uint16)
    check = zero = 0
    projection = full = direct = 0.0
    for t in range(LAYERS):
        start = process_time()
        first_uncertain = project(packed(coefficients, t), count, low, degree, words)
        assert first_uncertain == count, (t, first_uncertain)
        projection += process_time()-start
        check += (t+1)*int(words.sum())
        zero += count - np.count_nonzero(words)
        for j in samples.get(t, ()):
            a = offset(j)
            n = 1 + (y << (2*t)) // a
            assert n % WORD == 1
            start = process_time()
            result = recover(digits, a, t, n)
            full += process_time()-start
            start = process_time()
            expected = x % n
            direct += process_time()-start
            assert result == expected and int(words[j]) == result % WORD
            if count < COUNT:
                assert int(result) == pow(3, exponent, int(n))
    print("Prefix, degree, power bits, certified positions, zero words, weighted sum",
          exponent, degree, x.bit_length(), count*LAYERS, zero, check)
    print("Setup, projection, sample recovery, sample direct reductions (CPU s)",
          *(round(v, 6) for v in (setup, projection, full, direct)))
    return check


def experiment(project, actual):
    if actual:
        h, y = interval()
        assert y == h << POWER
        count = COUNT
        k = int(h >> (h.bit_length()-29))
        assert k == 365764697 and int(h >> (h.bit_length()-30)) == 2*k+1
        samples = {0: [0], 31: [count - 1]}
        degree_bounds(h)
    else:
        count = 32
        h = fmpz(lcm(*(offset(j) for j in range(count))))**2
        y = h << 1537
        k = 11*y.bit_length() // 10
        samples = {t: range(count) for t in range(LAYERS)}
    start = process_time()
    x = fmpz(3)**k
    print("Power CPU s", round(process_time()-start, 6))
    first = sweep(project, y, count, k, 1, x, samples)
    start = process_time()
    x = 3*(x*x)
    print("Square and multiply CPU s", round(process_time()-start, 6))
    second = sweep(project, y, count, 2*k+1, 3, x, samples)
    return first, second


def degree_bounds(h):
    """A necessary degree for exact rational lifting on one whole layer."""
    assert (1 << 50508) < 3**31867 and 3**15601 < (1 << 24727)
    survivors = 7149747
    width = h.bit_length() + POWER + 62
    print("Bits, k, minimum polynomial degree, minimum rational degree")
    for bits in (29, 30, 31, 32, 37, 40, 45, 49, 50):
        k = int(h >> (h.bit_length()-bits))
        bounds = []
        for t in range(LAYERS):
            size = h.bit_length() + POWER + 2*t
            capacity = (size-27)*survivors
            polynomial = 1 + (50508*k - (width+2)*31867) // (31867*size)
            denominator = 1 + ((capacity-width-2)*15601 - 24727*k) // (15601*size)
            assert 0 < denominator and 24727*k + 15601 < capacity*15601
            bounds.append((polynomial, min(polynomial, denominator)))
        degree, rational = map(min, zip(*bounds))
        print(bits, k, degree, rational)
    assert (degree, rational) == (3659825, 3489920)


def timing(folder):
    binary = Path(folder) / "prefix"
    source = Path(__file__).with_name("grid_prefix_bench.cpp")
    run(["rtk", "proxy", "clang++", "-std=c++17", "-O3", "-Wall", "-Wextra",
         "-isystem", "/opt/homebrew/opt/gmp/include", "-L/opt/homebrew/opt/gmp/lib",
         str(source), "-lgmpxx", "-lgmp", "-o", str(binary)], check=True)
    lines = []
    for limit, repeats in ((47, 15), (191, 9), (631, 3)):
        odd = odd_lcm(limit)
        while odd % 3 == 0:
            odd //= 3
        h = odd**2
        m = (h.bit_length()*POWER // 145228641) | 1
        d = (m + h.bit_length() + 2*limit.bit_length() + 3) // 2
        assert d <= m
        lines.append(f"{h} {m} {d} {repeats}\n")
    print("Y bits, shared prefix bits, individual GMP, common, common + prefix ms")
    run([str(binary)], input="".join(lines), text=True, check=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    with TemporaryDirectory() as folder:
        kernel = compile_kernel(folder)
        assert experiment(kernel, False) == (551542512, 548654520)
        timing(folder)
        if "--full" in argv:
            assert experiment(kernel, True) == (145133339924596, 145133121314720)
