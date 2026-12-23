"""Compare static transform and carry work with the same Clang PTX frontend."""

from collections import Counter
from pathlib import Path
import re
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_dither_lazy as lazy
from gfn_dither_columns import ROOT

# Match the scalar uint2 declaration in the earlier transform instruction count.
# These definitions support compilation to virtual instructions only.
RUNTIME = r"""
#pragma once
#include <stdint.h>
#include <cstdlib>
#define __CUDACC__ 1
#define __host__ __attribute__((host))
#define __device__ __attribute__((device))
#define __global__ __attribute__((global))
#define __forceinline__ inline __attribute__((always_inline))
#define __shared__ __attribute__((shared))
#define __launch_bounds__(...)
struct dim3 {
    unsigned x,y,z;
    constexpr dim3(unsigned a=1,unsigned b=1,unsigned c=1):x(a),y(b),z(c) {}
};
int cudaConfigureCall(dim3, dim3, size_t=0, void* =nullptr);
#include <__clang_cuda_builtin_vars.h>
struct uint2 {unsigned x,y;};
__device__ __forceinline__ unsigned __umulhi(unsigned x,unsigned y) {
    return ((uint64_t)x*y)>>32;
}
__device__ __forceinline__ int __mulhi(int x,int y) {
    return ((int64_t)x*y)>>32;
}
__device__ __forceinline__ unsigned __shfl_xor_sync(unsigned mask,unsigned x,unsigned delta) {
    return __nvvm_shfl_sync_bfly_i32(mask,x,delta,31);
}
"""

TRANSFORMS = r"""
#include "gfn_dither_columns.cuh"
#include "gfn_dither_shuffle.cuh"
template void dither_columns::square<true>(const unsigned*,unsigned*,const uint2*);
template void dither_columns::square<false>(const unsigned*,unsigned*,const uint2*);
template void dither_shuffle::square<true>(const unsigned*,unsigned*,const uint2*);
template void dither_shuffle::square<false>(const unsigned*,unsigned*,const uint2*);
"""

CARRY = r"""
#include <gfn_dither_carry.cuh>
using namespace dither_carry;
template void dither_carry::launch<true>(const U*,const uint8_t*,const uint16_t*,U*,uint8_t*,U);
"""


def kernel_bodies(folder, source, *flags):
    """Return SM75 virtual assembly alongside the instruction counts."""
    cmd = ["/opt/homebrew/opt/llvm@22/bin/clang++", "-std=c++17", "-I", folder,
           "-I", ROOT, "-x", "cuda", "--cuda-gpu-arch=sm_75", "-nocudainc",
           "-nocudalib", "-Xclang", "-target-feature", "-Xclang", "+ptx75",
           "-O3", "--cuda-device-only", "-S", *flags, "-", "-o", "-"]
    result = run(cmd, input=source, capture_output=True, text=True, timeout=30)
    if result.returncode:
        raise RuntimeError(result.stderr)
    for block in result.stdout.split(".visible .entry ")[1:]:
        name = block.split("(")[0]
        body = block.split("{",1)[1].split("\n}",1)[0]
        ops = Counter(re.findall(r"^\s*(?:@!?%p\d+\s+)?([a-z][\w.]+)\b",body,re.M))
        if any("local" in op or "call" in op for op in ops):
            raise ValueError(f"unexpected local storage or call in {name}")
        yield name, body, ops


def kernels(folder, source, *flags):
    for name, _, ops in kernel_bodies(folder, source, *flags):
        yield name, ops


def compare(folder):
    (folder/"cuda_runtime.h").write_text(RUNTIME)
    for name, ops in kernels(folder, TRANSFORMS):
        print(name.split("EE")[0], sum(ops.values()), "barriers", ops["bar.sync"],
              "shuffles", ops["shfl.sync.bfly.b32"])
    for d in lazy.AXES:
        reference = {"gfn_dither_carry.cuh": (ROOT/"gfn_dither_carry.cuh").read_text(),
                     "gfn_dither_plan.h": lazy.device.header(d)}
        for label, sources in [("reference", reference), ("lazy", lazy.sources(d))]:
            for name, body in sources.items():
                (folder/name).write_text(body)
            for name, ops in kernels(folder, CARRY, f"-DPACKED_D={d}u"):
                print(d, label, name.split("EE")[0], sum(ops.values()))


if __name__ == "__main__":
    with TemporaryDirectory() as tmp:
        compare(Path(tmp))
