"""Add an exact scaled-wide versus ordinary-lazy check to the paired host worker."""

from argparse import ArgumentParser
from ctypes import CDLL, c_bool
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np

from gfn_five_sources import _replace
from gfn_grid_t4 import CASES
from gfn_pair_connected import COMPILER
from gfn_skip_scale_split import FIRST, S


LENGTH = "constexpr uint64_t length = 1UL << 22;"
WIDE = (2130706433, 2113929217, 2088763393, 2013265921, 1811939329, 1711276033)
LAZY = (998244353, 985661441, 943718401, 935329793, 918552577, 897581057)


def patch(source):
    """Append a global host comparison to a staged quartet_lazy_validate.cpp."""
    if source.count(LENGTH) != 1 or "verify_scaled_equivalent(" in source:
        raise ValueError("expected the original full-width lazy validator")
    if 4*S >= (1 << 79)**3:
        raise ValueError("three digits no longer determine the scaled wrap")
    body = Path(__file__).with_suffix(".h").read_text()
    return source+"\n"+_replace(body, "HELD_SCALE", str(S))


def compile_check(folder, data, point, length):
    shift, d, _ = CASES[point]
    assert f"narrow[] = {{{', '.join(map(str, FIRST))}," in data["gfn_skip_export.cuh"]
    source = patch(data["quartet_lazy_validate.cpp"])
    if length != 1 << 22:
        source = _replace(source, LENGTH, f"constexpr uint64_t length = {length};")
    source += """
extern "C" bool check_scaled(const uint32_t* y, const uint32_t* x, const uint8_t* parity) {
    return verify_scaled_equivalent(y, x, parity);
}
"""
    (folder/"quartet_radix.h").write_text(data["quartet_radix.h"])
    unit = folder/"check.cpp"
    unit.write_text(source)
    library = folder/"check.so"
    run([*COMPILER, "-fsanitize-trap=undefined", "-shared", "-fPIC",
         f"-DQUARTET_ODD={d}ULL", f"-DPACKED_D={d}ULL", f"-DGFN_BASE_SHIFT={shift}",
         "-isystem", "/opt/homebrew/include", unit, "-L/opt/homebrew/lib",
         "-lgmpxx", "-lgmp", "-o", library], check=True, timeout=30)
    check = CDLL(str(library)).check_scaled
    matrix = np.ctypeslib.ndpointer(np.uint32, shape=(6, length), flags="C_CONTIGUOUS")
    parity = np.ctypeslib.ndpointer(np.uint8, shape=(length,), flags="C_CONTIGUOUS")
    check.argtypes = (matrix, matrix, parity)
    check.restype = c_bool
    return check


def words(digits, primes):
    return np.array([[x % q for x in digits] for q in primes], dtype=np.uint32)


def images(y, x):
    return words(y, WIDE), words(x, LAZY), np.array([v & 1 for v in x], dtype=np.uint8)


def value(digits, base):
    result = 0
    for digit in reversed(digits):
        result = base*result+digit
    return result


def balanced(number, base, length):
    """Direct integer oracle. The one missing residue uses the even-digit halo."""
    power = base**length
    bias = (base//2)*((power-1)//(base-1))
    number = (number+bias) % (power+1)
    if number == power:
        return [base//2]+[base//2-1]*(length-1)
    digits = []
    for _ in range(length):
        number, low = divmod(number, base)
        digits.append(low-base//2)
    return digits


def small(check, base, length):
    modulus = base**length+1
    inverse = pow(S, -1, modulus)
    half = base//2
    limit = half+(1 << 24)+1
    rng = Random(2026122111+base)
    vectors = [[v]*length for v in (0, 1, -1, half, -half, limit, -limit)]
    vectors += [[3]+[0]*(length-1), [0]*(length-1)+[1]]
    vectors.extend([rng.randint(-limit, limit) for _ in range(length)] for _ in range(128))
    wraps = set()
    for x in vectors:
        scaled = S*value(x, base)
        y = balanced(scaled, base, length)
        delta = scaled-value(y, base)
        assert delta % modulus == 0
        wraps.add((delta > 0)-(delta < 0))
        assert check(*images(y, x))
    assert wraps == {-1, 0, 1}

    # Coherent field and parity encodings, including the signed export limits.
    for i, digit, valid in ((0, half, True), (0, -half-1, True), (0, half+1, False),
                            (0, -half-2, False), (1, half, False), (1, -half-1, False)):
        y = [0]*length
        y[i] = digit
        x = balanced(inverse*value(y, base), base, length)
        assert check(*images(y, x)) == valid
    x = [limit+1]+[0]*(length-1)
    assert not check(*images(balanced(S*x[0], base, length), x))
    x = [3]+[0]*(length-1)
    assert not check(*images(x, x))
    assert not check(*images(balanced(3*(S+1), base, length), x))
    x = [0]*(length-1)+[1]
    cyclic = S*value(x, base) % (modulus-2)
    assert (cyclic-S*value(x, base)) % modulus
    assert not check(*images(balanced(cyclic, base, length), x))
    # With y=1 and x=0 all local divisions succeed. Only the wrap rejects it.
    assert not check(*images([1]+[0]*(length-1), [0]*length))
    y = balanced(S*value(x, base), base, length)
    data = images(y, x)
    for matrix in data[:2]:
        for plane in range(6):
            matrix[plane, -1] ^= 1
            assert not check(*data)
            matrix[plane, -1] ^= 1
    data[2][-1] ^= 1
    assert not check(*data)
    data[2][-1] ^= 1
    assert check(*data)
    print("short", len(vectors)+3, "matches, 22 rejections, wrap signs", sorted(wraps))


def physical(check, base, length):
    # The three zero high digits leave room for S. Repetition preserves the
    # integer equality, then a four-place negacyclic shift crosses the seam.
    rng = Random(2026122121+base)
    period = 256
    x = [rng.randrange(-base//2, base//2) for _ in range(period-3)]+[0]*3
    y = balanced(S*value(x, base), base, period)
    assert S*value(x, base) == value(y, base)
    x, y = [digits[-4:]+digits[:-4] for digits in (x, y)]
    data = [np.tile(part, length//period) for part in images(y, x)]
    for matrix, digits, primes in ((data[0], y, WIDE), (data[1], x, LAZY)):
        matrix[:, :4] = words([-v for v in digits[:4]], primes)
    start = monotonic()
    assert check(*data)
    passed = monotonic()
    data[2][-1] ^= 1
    assert not check(*data)
    print("physical digits", length, "match and late parity rejection, seconds",
          round(passed-start, 6), round(monotonic()-passed, 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable equivalence checks")
    from gfn_skip_wings_t4 import configuration

    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--full", action="store_true", help="also check both physical-length images")
    full = cli.parse_args().full
    for point, (shift, d, _) in CASES.items():
        data = configuration(point).payload()
        print(point, flush=True)
        for length in ([32, 1 << 22] if full else [32]):
            with TemporaryDirectory() as tmp:
                check = compile_check(Path(tmp), data, point, length)
                test = small if length == 32 else physical
                test(check, (d << shift)**2, length)
