"""Opt-in four-product GF61 radix-5 patch and a local, CPU-only comparison."""

from array import array
from hashlib import sha256
from itertools import chain, product
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory


M = (1 << 61) - 1
ROOT = 725554454131936870
STOCK = "71f648f21514a8002cb63f6be33a6da97659292481a376ba337f4240e4751d29"


def patch(text: str, *, paired=False) -> str:
    """Return a staged fft5.cl with the new butterfly only for FFT3161 middle 10."""
    if sha256(text.encode()).hexdigest() != STOCK:
        raise ValueError("expected the pinned, unmodified fft5.cl")
    start = text.index("// Radix-5 DFT", text.index("#if NTT_GF61"))
    end = text.index("void OVERLOAD fft5(GF61", start)
    butterfly = Path(__file__).with_suffix(".cl").read_text()
    gate = "WINOGRAD5 && " if paired else ""
    return (text[:start] + f"#if {gate}FFT_TYPE == FFT3161 && PFA == 5 && MIDDLE == 10\n"
            + butterfly + "#else\n" + text[start:end] + "#endif\n\n" + text[end:])


def bounds():
    """Check all nonwrapping cut points for the full input range of both callers."""
    assert ROOT == pow(37, (M - 1)//5, M) and ROOT != 1 and pow(ROOT, 5, M) == 1
    half = pow(2, -1, M)
    c1, c2 = ((pow(ROOT, j, M) + pow(ROOT, -j, M))*half % M for j in (1, 2))
    s1, s2 = ((pow(ROOT, j, M) - pow(ROOT, -j, M))*half % M for j in (1, 2))
    assert (2*(c1+c2) + 1) % M == 0
    delta = (c2-c1)*half % M
    diff = (s1-s2) % M
    negative_sum = (-s1-s2) % M
    assert (delta, s2, diff, negative_sum) == (
        411512974590175583, 359591414418026295, 1353936766607509646, 232723413770131715)

    # pfaMiddleIn ends each cmul with modM61. On the inverse side the
    # radix-2 pfaRowMiddle ends with X2, whose add and sub also use modM61.
    # Folding any unsigned 64-bit value gives at most M + (2^64-1 >> 61).
    limit = (1 << 64) - 1
    cap = M + 7
    assert 4*cap <= limit                          # sum before the first fold
    assert 2*M >= cap and 3*M >= 2*cap             # r, v and p-q+3M nonnegative
    pair = 2*M + cap                              # upper bound on r and v
    contrast = 3*M + 2*cap                        # upper bound on p-q+3M
    factors = [(contrast, delta), (2*pair, s2), (pair, diff), (pair, negative_sum)]
    for x, c in factors:
        assert x+c <= limit and 8*c <= limit      # mul64s condition and X8(c)
    shared = 2*pair*s2
    raw = (contrast*delta, shared+pair*diff, shared+pair*negative_sum)
    for value, n in zip(raw, (1, 3, 2)):
        assert value < n*M*M and value*8 < 1 << 128

    # weakModM61q folds a product P to (P & M) + (P >> 61), including
    # the x8 implementation. shr(sum,2) is sum/4 in the field.
    h, odd1, odd2 = (M + (value >> 61) for value in raw)
    low = -((cap >> 2) + (3 << 59))
    ranges = [
        (0, 2*cap),
        (low-h+3*M, cap+odd1+3*M),
        (low+2*M, cap+h+odd2+2*M),
        (low-odd2+4*M, cap+h+4*M),
        (low-h-odd1+7*M, cap+7*M),
    ]
    assert all(0 <= lo <= hi <= limit for lo, hi in ranges)
    assert ranges[4][1] == limit
    print("Pre-fold bounds, inclusive", ranges)


def examples():
    """Pack independent scalar cases into GF61 lanes with a direct DFT oracle."""
    edges = (0, 1, 2, M//2, M-1, M, M+1, M+7)
    rng = Random(389151821)
    random_rows = (tuple(rng.randrange(M+8) for _ in range(5)) for _ in range(8192))
    cases = chain(product(edges, repeat=5), random_rows)
    matrix = [[pow(ROOT, i*j, M) for i in range(5)] for j in range(5)]

    def dft(row):
        return [sum(x*w for x, w in zip(row, weights)) % M for weights in matrix]

    packet = array("Q")
    for real in cases:
        imag = next(cases)
        for pair in chain(zip(real, imag), zip(dft(real), dft(imag))):
            packet.extend(pair)
    assert packet.itemsize == 8 and len(packet) == 40960*10
    return packet.tobytes()


# Build the two kernels against the actual portable branches of cl/math.cl.
# Clang vectors provide the unsigned component arithmetic used in OpenCL.
HOST = r"""
#include <stdint.h>
#include <stdio.h>
typedef int32_t i32;
typedef uint32_t u32;
typedef int64_t i64;
typedef uint64_t u64;
typedef u32 uint2 __attribute__((ext_vector_type(2)));
typedef u64 Z61;
typedef Z61 GF61 __attribute__((ext_vector_type(2)));
typedef const GF61* TrigGF61;
#define U2(a,b) GF61{a,b}
#define OVERLOAD
#define OPAQUE(x)
#define TFLOAD(p) (*(p))
#define as_ulong(x) __builtin_bit_cast(u64,x)
#define mul_hi(a,b) ((u32)(((u64)(a)*(b)) >> 32))
#define NTT_GF61 1
#define PFA 5
#define PFA_W61 725554454131936870u
#define MIDDLE 10
#define HAS_PTX 0
#define CMUL61_ONE 1
#define FFT_TYPE 1
#define FFT3161 1
#define RE(a) (a).x
#define IM(a) (a).y
#include "cl/math.cl"
namespace stock {
#include "cl/fft5.cl"
}
namespace candidate {
#define WINOGRAD5 1
#include "candidate.cl"
}

int main() {
  static_assert(sizeof(GF61) == 16);
  GF61 input[5], original[5], modified[5], expected[5];
  for (unsigned row = 0; row < 40960; row += 2) {
    if (fread(input, sizeof(GF61), 5, stdin) != 5 ||
        fread(expected, sizeof(GF61), 5, stdin) != 5) return 1;
    for (int j = 0; j < 5; ++j) original[j] = modified[j] = input[j];
    stock::fft5(original);
    candidate::fft5(modified);
    for (int j = 0; j < 5; ++j) {
      for (int lane = 0; lane < 2; ++lane) {
        u64 a = original[j][lane], b = modified[j][lane];
        if (a > M61+7 || b > M61+7 || a%M61 != expected[j][lane] || a%M61 != b%M61) {
          fprintf(stderr, "DFT mismatch case %u frequency %d\n", row+lane, j);
          return 2;
        }
      }
    }
    // pfaIdftR calls the same transform and reverses outputs 1 through 4.
    candidate::fft5(modified);
    for (int j = 0; j < 5; ++j)
      for (int lane = 0; lane < 2; ++lane)
        if (modified[(5-j)%5][lane]%M61 != (5*input[j][lane])%M61) return 3;
  }
  return fgetc(stdin) == EOF ? 0 : 4;
}
"""


def host_check():
    from mersenne_native_build import PRPLL, REVISION

    if (PRPLL / "revision").read_text().strip() != REVISION:
        raise ValueError("unexpected PRPLL revision")
    src = PRPLL / "src"
    candidate = patch((src / "cl/fft5.cl").read_text(), paired=True)
    packet = examples()
    with TemporaryDirectory() as folder:
        (Path(folder) / "candidate.cl").write_text(candidate)
        for scaled in (0, 1):
            command = ["clang++", "-std=c++17", "-O1", "-Wno-unused-value",
                       f"-DCMUL61_K={scaled}", "-I", src, "-xc++", "-", "-o", "check"]
            subprocess.run(command, cwd=folder, input=HOST, text=True, check=True, timeout=15)
            subprocess.run(["./check"], cwd=folder, input=packet, check=True, timeout=5)
            print(f"Q61X8={scaled} passed 40,960 scalar DFT and inverse cases")


if __name__ == "__main__":
    bounds()
    host_check()
