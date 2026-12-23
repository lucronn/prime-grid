"""Compare the host build of the wide GFN screen with exact Python arithmetic."""

from collections import Counter
from ctypes import CDLL, POINTER, c_uint64
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
RADIX = 1 << 75
POWER = 1 << 22
BASES = (90_999_989, 77_137_957)
SEED = 20261220972
SAMPLES = 512

# bits, k, generator a, root a**k mod q, ordinary residue for D=90,999,989.
# The roots and negative controls were independently checked with FLINT and GMP.
CONTROLS = (
    (62, 549755813795, 21, 0x35926671636CBCB2, 0x3326F16CFB87ADE2),
    (64, 2199023255481, 7, 0xDFC2A6185CBBB477, 0xFA1BE58BE6853CBA),
    (65, 4398046511085, 7, 0x1_C9106A2ACCC2908D, 0x1_8379AB04D5228D90),
    (67, 17592186044411, 3, 0x6_F890BB215721AA82, 0x5_3AE2DF4BF5609361),
    (69, 70368744177551, 3, 0x12_81377A19FDA6557F, 0x17_B0524BA8C41FD3CB),
    (72, 562949953421129, 3, 0xA3_F835331376FB87E5, 0xF3_700DA5F0CDB3C6ED),
)


def build(folder):
    program = """
#include "gfn_screen.cuh"
using namespace gfn_screen;

static void emit(W*& out, Big x) {
    *out++ = W(x);
    *out++ = W(x >> 64);
}

extern "C" void inspect_position(W k, W* out) {
    const Position p(k);
    emit(out, p.q);
    emit(out, p.modulus.value());
    emit(out, p.minus);
    emit(out, p.candidate(high_d));
    emit(out, p.candidate(low_d));
}

extern "C" void inspect_input(W k, W lo, W hi, W* out) {
    const Position p(k);
    const Big x = (Big(hi) << 64) | lo;
    emit(out, p.shift(x));
    emit(out, p.square(Digits(x)).value());
    emit(out, p.square(Digits(x+p.q)).value());
    emit(out, p.positive_control(x));
}
"""
    path = Path(folder)/"screen.so"
    subprocess.run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
                    "-shared", "-fPIC", "-I", str(HERE), "-x", "c++", "-", "-o", path],
                   input=program, text=True, check=True, timeout=15)
    library = CDLL(str(path))
    library.inspect_position.argtypes = [c_uint64, POINTER(c_uint64)]
    library.inspect_position.restype = None
    library.inspect_input.argtypes = [c_uint64, c_uint64, c_uint64, POINTER(c_uint64)]
    library.inspect_input.restype = None
    return library


def read(function, count, *args):
    words = (c_uint64 * (2*count))()
    function(*args, words)
    return [words[j] + (words[j+1] << 64) for j in range(0, len(words), 2)]


def check_position(library, k):
    q = (k << 23)+1
    modulus, digits, minus, *results = read(library.inspect_position, 5, k)
    assert modulus == digits == q and minus == (-RADIX) % q, k
    residues = [pow(d << 53, POWER, q) for d in BASES]
    for d, result, expected in zip(BASES, results, residues):
        # The header keeps the final value in Montgomery form, including hits.
        assert result == expected*RADIX % q, (k, d, result, expected)
        assert (result == minus) == (expected == q-1), (k, d)
    return residues


def check_input(library, k, x):
    q = (k << 23)+1
    assert 0 <= x < q
    shift, square, redundant, result = read(library.inspect_input, 4, k, x % (1 << 64), x >> 64)
    assert shift == (x << 25) % q, (k, x, shift)
    for value in (square, redundant):
        assert 2*value < 3*q and value*RADIX % q == x*x % q, (k, x, value)
    expected = pow(x, POWER, q)
    assert result == expected*RADIX % q, (k, x, result, expected)
    return expected


def validate(library):
    rng = Random(SEED)
    stats = Counter()
    for bits in range(62, 73):
        start, stop = 1 << (bits-24), 1 << (bits-23)
        positions = [*range(start, start+8), *range(stop-8, stop)]
        positions.extend(rng.sample(range(start+8, stop-8), SAMPLES))
        assert any(((k << 23)+1) % 3 == 0 for k in positions)
        for k in positions:
            q = (k << 23)+1
            assert q.bit_length() == bits
            check_position(library, k)
            stats["positions"] += 1
            stats["even k"] += k % 2 == 0
            stats["composite q divisible by 3"] += q % 3 == 0
            # Straddle a quotient boundary where floating rounding can choose
            # either neighboring integer. q-1 also exercises the high carry.
            boundary = rng.randrange(1, 1 << 25)*q >> 25
            for x in (0, 1, 1 << 50, boundary, boundary+1, q-1):
                check_input(library, k, x)
                stats["shift inputs"] += 1
    for bits, k, a, root, negative in CONTROLS:
        q = (k << 23)+1
        assert q.bit_length() == bits and pow(a, k, q) == root
        assert check_input(library, k, root) == q-1
        assert check_position(library, k)[0] == negative != q-1
        stats["control pairs"] += 1
    print("Bands 62 through 72, seed", SEED, dict(stats))
    print("Candidate residues", 2*(stats["positions"]+stats["control pairs"]),
          "square checks", 2*(stats["shift inputs"]+stats["control pairs"]))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with TemporaryDirectory() as folder:
        validate(build(folder))
