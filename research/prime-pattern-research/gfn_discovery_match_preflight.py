"""Compile both T4 units offline and check the shipped worker and device entry points."""

from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory

from gfn_discovery_match_t4 import UNIT, configuration, manifest
from gfn_discovery_shift_launch import CLANG, EXTRA, HOST, RUNTIME, SHUFFLE, STUB, WARP
from gfn_dither_columns_ptx import kernel_bodies
import gfn_t4


DECLARATIONS = """
template<class T> int cudaMalloc(T**,size_t);
template<class T> int cudaMemcpyToSymbol(const T&,const void*,size_t);
int cudaDeviceSynchronize();
long getrandom(void*,size_t,unsigned);
__device__ inline unsigned min(unsigned a, unsigned b) { return a < b ? a : b; }
__host__ __device__ inline uint2 make_uint2(unsigned x,unsigned y) { return {x,y}; }
"""


def worker(folder, trial):
    """Import only what the remote process receives, without the project path."""
    code = f"""
import {Path(trial.driver).stem} as driver
from gfn_dither_case import POINT
trial = driver.configuration(POINT)
assert trial.files == {trial.files!r}
assert trial.identity == {trial.identity!r}
assert trial.build("g++-13", True) == {trial.build("g++-13", True)!r}
assert trial.build("g++-12", False) == {trial.build("g++-12", False)!r}
"""
    run([sys.executable, "-B", "-E", "-S", "-c", code], cwd=folder, check=True, timeout=10)


def check(folder, point, *, driver=configuration, parity_kernels=8):
    trial = driver(point)
    data, _ = gfn_t4.package(gfn_t4.supervisor(trial))
    for name, source in data.items():
        (folder/name).write_text(source)
    worker(folder, trial)
    print(point, "worker, files and manifest", len(data), manifest(data))
    (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA+SHUFFLE+HOST+DECLARATIONS)
    (folder/"cooperative_groups.h").write_text(STUB)
    flags = [arg for arg in trial.build("g++-13", False) if arg.startswith("-D")]
    flags += ["-isystem", "/opt/homebrew/include"]
    symbols = set()
    for unit, prefix in (("gfn_pair_trial.cu", "4ring"), (UNIT, "11parity_ring")):
        run([CLANG, "-std=c++17", "-I.", "-x", "cuda", "--cuda-gpu-arch=sm_75",
             "-nocudainc", "-nocudalib", "-fsyntax-only", *flags, unit],
            cwd=folder, check=True, timeout=30)
        kernels = list(kernel_bodies(folder, f"#include <{unit}>\n", *flags))
        for name, body, ops in kernels:
            assert name not in symbols, name
            symbols.add(name)
        if unit == UNIT:
            assert len(kernels) == parity_kernels
        for a in (1, 3):
            symbol = f"_ZN{prefix}8pipelineILi{a}EEE"
            (body, ops), = [(body, ops) for name, body, ops in kernels if name.startswith(symbol)]
            if unit == UNIT:
                assert ops["ld.global.b8"] == 4 and ops["st.global.b8"] == 1
                assert ops["ld.const.b32"] == ops["bar.sync"] == ops["bar.warp.sync"] == 1
                assert body.count("barrier.sync 1, 512;") == 2 and body.count("barrier.sync 2, 512;") == 1
            print(prefix, "multiplier", a, "PTX instructions", sum(ops.values()))
    print(point, "distinct CUDA kernels", len(symbols))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable comparison checks")
    for point in ("four", "one"):
        with TemporaryDirectory() as temp:
            check(Path(temp), point)
