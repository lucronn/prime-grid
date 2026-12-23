"""Check both generated wave screen layouts with the local Clang CUDA frontend."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_dither_columns_ptx import RUNTIME
from gfn_ring_stream_preflight import HOST
from gfn_wave_t4 import configuration, windows
from gfn_wave_confirm import Confirmation


BUILTINS = r"""
template<class F> int cudaFuncGetAttributes(cudaFuncAttributes*,F) {return 0;}
template<class F> int cudaOccupancyMaxActiveBlocksPerMultiprocessor(int*,F,int,size_t) {return 0;}
template<class T> int cudaMalloc(T** ptr,size_t n) {
    return cudaMalloc(reinterpret_cast<void**>(ptr),n);
}
struct uint4 { unsigned x,y,z,w; };
inline uint4 make_uint4(unsigned a,unsigned b,unsigned c,unsigned d) {return {a,b,c,d};}
__device__ int __clzll(unsigned long long);
__device__ int __ffs(unsigned);
__device__ int __popc(unsigned);
__device__ unsigned atomicOr(unsigned*,unsigned);
__device__ unsigned atomicExch(unsigned*,unsigned);
__device__ unsigned atomicAdd(unsigned*,unsigned);
__device__ unsigned long long atomicAdd(unsigned long long*,unsigned long long);
"""


def check(folder):
    tested = set()
    for index in (0, 1):
        trial = Confirmation if index else configuration(0)
        payload = trial.payload()
        assert set(payload) == set(trial.files)
        for key, source in payload.items():
            (folder/key).write_text(source)
        (folder/"cuda_runtime.h").write_text(RUNTIME+HOST+BUILTINS)
        run(["/opt/homebrew/opt/llvm@22/bin/clang++", "-std=c++17", "-I", folder,
             "-x", "cuda", "--cuda-gpu-arch=sm_75", "-nocudainc", "-nocudalib",
             "-include", "cuda_runtime.h", "-fsyntax-only", folder/"gfn_progression.cu"],
            check=True, timeout=25)
        for band, start, _ in windows(index):
            assert start >> (band-25) == 1 and start < 5 << 57 and start != 13 << 55
            assert start not in tested
            tested.add(start)
        print("Checked sm_75 trial", index, "cumulative distinct scored windows", len(tested))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable check assertions")
    with TemporaryDirectory() as tmp:
        check(Path(tmp))
