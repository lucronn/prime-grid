"""Check the GPU residue formula and archived lazy conversion against Python integers."""

from ctypes import CDLL, POINTER, c_int32, c_uint32
from itertools import product
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
FIELDS = (998244353, 985661441, 943718401, 935329793, 918552577, 897581057)
MASK = (1 << 32)-1
LIMIT = 1 << 80


def build(folder):
    path = HERE.parent/"eff-prime-search"/"quartet_lazy_carry.cuh"
    source = path.read_text()
    old = source[source.index("template<U q>\n__device__ __forceinline__ U residue"):
                 source.index("template<U a>\n__global__ void carry")]
    calls = "\n".join(f"*out++ = {impl}::residue<{q}>(lo, mid, hi);"
                      for impl in ("gfn_fast", "quartet_lazy") for q in FIELDS)
    program = f"""
#include <stdint.h>
#define __device__
#define __forceinline__ inline
inline uint32_t __umulhi(uint32_t x, uint32_t y) {{ return uint64_t(x)*y >> 32; }}
#include "gfn_fast_residue.cuh"
namespace quartet_lazy {{
using U = uint32_t;
using S = int32_t;
using W = uint64_t;
{old}
}}
extern "C" void convert(uint32_t lo, uint32_t mid, int32_t hi, uint32_t* out) {{
    {calls}
}}
"""
    library = folder/"residue.so"
    subprocess.run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
                    "-shared", "-fPIC", "-I", str(HERE), "-x", "c++", "-", "-o", library],
                   input=program, text=True, check=True, timeout=15)
    convert = CDLL(str(library)).convert
    convert.argtypes = [c_uint32, c_uint32, c_int32, POINTER(c_uint32)]
    convert.restype = None
    return convert


def digits():
    words = (0, 1, (1 << 21)-1, 1 << 21, (1 << 31)-1, 1 << 31, MASK-1, MASK)
    for lo, mid, hi in product(words, words, (-65536, -65535, -1, 0, 1, 65534, 65535)):
        yield lo + (mid << 32) + (hi << 64)
    for d in (77_137_917, 90_999_999):
        bound = (d << 52) + (1 << 24) + 1
        for i in range(4):
            yield bound-i
            yield -bound+i
    rng = Random(2026122153)
    for q in FIELDS:
        for _ in range(512):
            multiple = q*rng.randrange(-(LIMIT//q)+1, LIMIT//q)
            for delta in (-1, 0, 1):
                yield multiple+delta
    for _ in range(16384):
        yield rng.randrange(-LIMIT, LIMIT)


def verify(convert):
    result = (c_uint32 * (2*len(FIELDS)))()
    for count, value in enumerate(digits(), 1):
        assert -LIMIT <= value < LIMIT
        convert(value & MASK, (value >> 32) & MASK, value >> 64, result)
        expected = [value % q for q in FIELDS]
        assert list(result) == expected*2, (value, list(result), expected)
    print("Signed digits, field checks per implementation", count, count*len(FIELDS))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with TemporaryDirectory() as folder:
        verify(build(Path(folder)))
