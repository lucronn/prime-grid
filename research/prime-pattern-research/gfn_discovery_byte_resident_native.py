"""Prepare matched SM75 resident PTX for gfn_discovery_byte_fan_native.py build."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path
import re
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_discovery_shift_launch import CLANG, EXTRA, RUNTIME, SHUFFLE, WARP
from gfn_family_column_middle import LINK, sources as scalar_sources
from gfn_five_sources import _replace


# Device-only model of CUDA 13's driver_abi.h and sync.h, for cooperative
# SM75 launches. Include the workspace test, two CTA barriers, release
# update and acquire polling. A CTA-only stub would understate live ranges.
GRID = r"""
#pragma once
#include <cuda_runtime.h>
namespace cooperative_groups {
struct grid_group {
    unsigned long long workspace;
    __device__ __forceinline__ void sync() const {
        if (!workspace) asm volatile("trap;");
        __syncthreads();
        if ((threadIdx.x | threadIdx.y | threadIdx.z) == 0) {
            const unsigned blocks = gridDim.x * gridDim.y * gridDim.z;
            const bool first = (blockIdx.x | blockIdx.y | blockIdx.z) == 0;
            const unsigned increment = first ? 0x80000001u - blocks : 1;
            const auto counter = workspace + sizeof(unsigned);
            unsigned old, now;
            asm volatile("atom.add.release.gpu.u32 %0,[%1],%2;"
                         : "=r"(old) : "l"(counter), "r"(increment) : "memory");
            do {
                asm volatile("ld.acquire.gpu.u32 %0,[%1];"
                             : "=r"(now) : "l"(counter) : "memory");
            } while ((old >> 31) == (now >> 31));
        }
        __syncthreads();
    }
};
__device__ __forceinline__ grid_group this_grid() {
    unsigned high, low;
    asm("mov.u32 %0, %%envreg2;" : "=r"(low));
    asm("mov.u32 %0, %%envreg1;" : "=r"(high));
    return {(static_cast<unsigned long long>(high) << 32) | low};
}
}
"""


def local_indices(sources):
    """Keep index-dependent addresses out of the loop preheader."""
    dispatch = "gfn_skipped_dispatch.cuh"
    ring = "gfn_skipped_direct_ring.cuh"
    control, resident = sources[dispatch].split("namespace resident {")
    original = "        const U word = dispatch_words[1][id][epoch];"
    read = """        int lane, id;
        asm volatile("mov.u32 %0, %%tid.x; mov.u32 %1, %%ctaid.x;" : "=r"(lane),"=r"(id));
"""
    sources[dispatch] = control + "namespace resident {" + _replace(resident, original, read + original)
    lane = "const int lane = threadIdx.x%threads;"
    assert sources[ring].count(lane) == 2
    sources[ring] = sources[ring].replace(lane, """unsigned raw_index;
    asm volatile("mov.u32 %0, %%tid.x;" : "=r"(raw_index));
    const int lane = raw_index%threads;""")


def compile_link(sources, mode="local"):
    """Keep the actual launch handles and their four template instantiations."""
    runtime = _replace(RUNTIME, "#define __launch_bounds__(...)",
                       "#define __launch_bounds__(n,m) __attribute__((launch_bounds(n,m)))")
    # Match the signed wide product used in the isolated fan comparison.
    header = "gfn_parity_oriented.cuh"
    original = "return S((I(x)*y+(I(1)<<31))>>32);"
    wide = """#if defined(__CUDA_ARCH__)
    I value;
    asm("mul.wide.s32 %0, %1, %2;" : "=l"(value) : "r"(x), "r"(y));
    return S((value+(I(1)<<31))>>32);
#else
    """ + original + """
#endif"""
    grid = GRID
    if mode != "plain":
        local_indices(sources)
    if mode == "local":
        grid = _replace(grid, "const bool first = (blockIdx.x | blockIdx.y | blockIdx.z) == 0;",
                        """unsigned bx;
            asm volatile("mov.u32 %0, %%ctaid.x;" : "=r"(bx));
            const bool first = (bx | blockIdx.y | blockIdx.z) == 0;""")
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, text in sources.items():
            if name == header:
                text = _replace(text, original, wide)
            (folder / name).write_text(text)
        (folder / "cuda_runtime.h").write_text(runtime + WARP + EXTRA + SHUFFLE)
        (folder / "cooperative_groups.h").write_text(grid)
        cmd = [CLANG, "-std=c++17", "-I.", "-x", "cuda", "--cuda-gpu-arch=sm_75",
               "-nocudainc", "-nocudalib", "-Xclang", "-target-feature", "-Xclang", "+ptx75",
               "-O3", "--cuda-device-only", "-S", "-isystem", "/opt/homebrew/include",
               LINK, "-o", "-"]
        return run(cmd, cwd=folder, text=True, stdout=-1, timeout=45, check=True).stdout


def inspect(label, ptx):
    kernels = set()
    assert "dispatch_wordsE[48640]" in ptx
    for section in ptx.split(".visible .entry ")[1:]:
        name = section.partition("(")[0]
        group, factor = re.match(r"_ZN\d+(resident|folded_ring)8pipelineILi([13])E", name).groups()
        assert (group, factor) not in kernels
        kernels.add((group, factor))
        bounds, body = section.split("{", 1)
        assert re.search(r"\.maxntid\s+1024\b", bounds)
        assert re.search(r"\.minnctapersm\s+1\b", bounds)
        body = body.split("\n}", 1)[0]
        ops = Counter(re.findall(r"^\s*(?:@!?%p\d+\s+)?([a-z][\w.]+)\b", body, re.M))
        assert not any("local" in op or "call" in op for op in ops)
        assert ops["atom.add.release.gpu.u32"] == ops["ld.acquire.gpu.u32"] == 1
        assert ops["bar.sync"] == 2 + (group == "resident")
        assert body.count("barrier.sync 1, 512;") == 2 and body.count("barrier.sync 2, 512;") == 1
        assert ops["ld.const.b32"] == 1 + (group == "resident")
        assert ops["ld.global.b8"] == 4 and ops["st.global.b8"] == 1
        mma = ops["mma.sync.aligned.m8n8k16.row.col.s32.u8.s8.s32"]
        expected = {"S": 0, "M": 96, "F": 64}
        assert mma == (expected[label] if group == "resident" else 0)
        if label != "S" and group == "resident":
            assert ops["ld.global.v2.u64"] == ops["st.shared.v2.u64"] == 1
        print(label, group, factor, "PTX sites", ops.total(), "MMA", mma,
              {op: n for op, n in ops.items() if op.startswith(("ld.", "st.", "shfl."))})
    assert len(kernels) == 4


def prepare(path, only=None, mode="local"):
    for label in ("S", "M", "F"):
        if only and label != only:
            continue
        if label == "S":
            sources = scalar_sources()
        else:
            from gfn_discovery_byte_resident import sources as fan_sources
            sources = fan_sources(four=label == "F")
        ptx = compile_link(sources, mode)
        inspect(label, ptx)
        folder = path / label
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "fan.ptx").write_text(ptx)
        print(label, "PTX", sha256(ptx.encode()).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable kernel checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("prepare",))
    parser.add_argument("path", type=Path)
    parser.add_argument("--only", choices=("S", "M", "F"))
    parser.add_argument("--mode", choices=("plain", "epoch", "local"), default="local")
    args = parser.parse_args()
    prepare(args.path, args.only, args.mode)
