"""Exercise the actual bridge and carry code on a small grid against Python integers."""

from ctypes import CDLL, POINTER, c_uint8, c_uint32
from pathlib import Path
from random import Random
import re
import subprocess
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
ENGINE = HERE.parent/"eff-prime-search"
LENGTH = 517  # Two complete comparison tiles, then a short tail.
D = 90_999_989
B = D << 53
MODULUS = B**LENGTH + 1
LAZY_BOUND = B//2 + (1 << 24) + 1
REGULAR_BOUND = B + (1 << 24)
Words = c_uint32 * (6*LENGTH)
Flags = c_uint8 * LENGTH


def fields(name):
    source = (ENGINE/name).read_text()
    return tuple(map(int, re.search(r"constexpr U primes\[\] = \{([0-9, ]+)\}", source)[1].split(",")))


REGULAR = fields("quartet_bench.cu")
LAZY = fields("quartet_lazy.cuh")


def build(folder):
    carry = (ENGINE/"quartet_carry.cuh").read_text()
    encode = carry[carry.index("template<U q>\n__device__ __forceinline__ U residue"):
                   carry.index("template<U a>\n__global__ void carry")]
    bridge = (HERE/"gfn_bridge.cuh").read_text().split("} // namespace bridge")[0]
    # Run each tile in descending lane order so its neighbor's shared carry
    # has already been published when the simulated barrier is crossed.
    program = f"""
#include <stdint.h>
#define QUARTET_ODD {D}
#include "quartet_radix.h"
using U = uint32_t;
namespace transform {{
constexpr U size = {LENGTH};
constexpr U primes[] = {{{','.join(map(str, REGULAR))}}};
}}
namespace lazy {{ constexpr U primes[] = {{{','.join(map(str, LAZY))}}}; }}
#define __CUDA__
#define __device__
#define __global__
#define __forceinline__ inline
#define __shared__ static
#define __syncthreads() ((void)0)
struct {{ U x; }} blockIdx, threadIdx;
inline void atomicOr(U* dst, U mask) {{ *dst |= mask; }}
inline U __umulhi(U a, U b) {{ return (uint64_t(a)*b)>>32; }}
namespace quartet_carry {{
using W = uint64_t;
using S = int32_t;
{encode}
}}
{bridge.replace('#pragma once', '')}
}} }}
extern "C" U run(U* out, U* lhs, U* rhs, uint8_t* parity) {{
    using namespace gfn::bridge;
    U status = 0;
    const U stride = parity ? threads : threads-1;
    for (U start = 0; start < length; start += stride) {{
        blockIdx.x = start/stride;
        for (U lane = threads; lane > 0; --lane) {{
            threadIdx.x = lane-1;
            if (parity) widen_kernel(out, lhs, parity, &status);
            else compare_kernel(lhs, rhs, &status);
        }}
    }}
    return status;
}}
"""
    library = Path(folder)/"bridge.so"
    subprocess.run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
                    "-shared", "-fPIC", "-I", str(ENGINE), "-x", "c++", "-", "-o", library],
                   input=program, text=True, check=True, timeout=15)
    run = CDLL(str(library)).run
    run.argtypes = [POINTER(c_uint32)]*3 + [POINTER(c_uint8)]
    run.restype = c_uint32
    return run


def pack(digits, primes=REGULAR):
    return Words(*(digit % q for q in primes for digit in digits))


def integer(digits):
    value = 0
    for digit in reversed(digits):
        value = value*B + digit
    return value


def validate(run):
    rng = Random(20261220891)
    values = [0, 1, -1, LAZY_BOUND, -LAZY_BOUND, B//2, -B//2]
    for bits in (32, 53, 64):
        values.extend(s*((1 << bits)+j) for s in (-1, 1) for j in (-1, 0, 1))
    values += [rng.randint(-LAZY_BOUND, LAZY_BOUND) for _ in range(LENGTH-len(values))]
    lazy, wide = pack(values, LAZY), Words()
    flags = Flags(*(x & 1 for x in values))
    assert run(wide, lazy, None, flags) == 0 and bytes(wide) == bytes(pack(values))
    for j, p in enumerate(LAZY):
        offset = j*LENGTH
        for invalid in (1, p):
            lazy[offset] = invalid
            assert run(wide, lazy, None, flags) == 1
        lazy[offset] = 0
    for parity in (1, 2):
        flags[0] = parity
        assert run(wide, lazy, None, flags) == 1
    flags[0] = 0
    for sign in (-1, 1):
        bad = [sign*(LAZY_BOUND+1)] + values[1:]
        assert run(wide, pack(bad, LAZY), None, flags) == 1
        regular = pack([sign*(REGULAR_BOUND+1)] + values[1:])
        assert run(None, regular, regular, None) & 2
    for j, p in enumerate(REGULAR):
        for invalid in (1, p):
            regular = pack(values)
            regular[j*LENGTH] = invalid
            assert run(None, regular, regular, None) & 2

    comparisons = 0

    def check(left, right=None):
        nonlocal comparisons
        wanted = (integer(left)-(0 if right is None else integer(right))) % MODULUS
        status = run(None, pack(left), None if right is None else pack(right), None)
        assert status == (4 if wanted else 0)
        comparisons += 1

    for endpoint in range(-2, 3):
        carries = [endpoint]+[rng.randint(-2, 2) for _ in range(LENGTH-1)]+[-endpoint]
        delta = [B*y-x for x, y in zip(carries, carries[1:])]
        left = [rng.randint(max(v, 0)-REGULAR_BOUND, min(v, 0)+REGULAR_BOUND) for v in delta]
        right = [x-v for x, v in zip(left, delta, strict=True)]
        check(left, right)
        check(right, left)
        check(left, left)
        for i in (0, 1, 254, 255, 256, 509, 510, 511, LENGTH-1):
            wrong = left.copy()
            wrong[i] += -1 if wrong[i] > 0 else 1
            check(wrong, right)
    check([0]*LENGTH)
    check([B, -1]+[0]*(LENGTH-2))
    check([1]+[0]*(LENGTH-2)+[B])
    check([-1]+[0]*(LENGTH-2)+[B])
    print("D, converted digits, comparisons, malformed inputs", D, LENGTH, comparisons, 30)


if __name__ == "__main__":
    with TemporaryDirectory() as folder:
        validate(build(folder))
