"""Check the packed parity trial with Clang CUDA and a single-threaded host replay."""

from pathlib import Path
from subprocess import PIPE, run
import sys
from tempfile import TemporaryDirectory

from gfn_discovery_grid_receipt import CONTROL_BITS, group
from gfn_discovery_grid_t4 import UNIT, configuration, windows
from gfn_five_sources import _replace
from gfn_wave_preflight import BUILTINS, HOST, RUNTIME


# One virtual lane executes each full phase between barriers. This checks
# addresses, the exact modular arithmetic and the device table encoding.
SERIAL = r"""
#include <cstdint>
#include <cstring>
#define __device__
#define __host__
#define __global__
#define __forceinline__ inline
#define __launch_bounds__(...)
#define __shared__
inline void __syncthreads() {}
struct uint4 { uint32_t x,y,z,w; };
uint4 make_uint4(unsigned a,unsigned b,unsigned c,unsigned d) { return {a,b,c,d}; }
unsigned __umulhi(unsigned a,unsigned b) { return (uint64_t(a)*b)>>32; }
int __clzll(unsigned long long value) { return __builtin_clzll(value); }
unsigned atomicOr(unsigned* ptr,unsigned v) { auto old=*ptr; *ptr|=v; return old; }
unsigned atomicExch(unsigned* ptr,unsigned v) { auto old=*ptr; *ptr=v; return old; }
using Counter = unsigned long long;
Counter atomicAdd(Counter* ptr,Counter v) { auto old=*ptr; *ptr+=v; return old; }
struct { unsigned x; } blockIdx;
"""

SERIAL_GATE = r"""
        for (U block=0; block<blocks; ++block) {
            const W first = start+W(block)*width;
            bool marked[width]{};
            for (U i=0; i<2696; ++i)
                for (U j=gate_detail::first_strike(rows[i],first); j<width; j+=rows[i].w)
                    marked[j] = true;
            counts[block] = 0;
            for (U j=0; j<width; ++j) {
                if (marked[j]) continue;
                ++counts[block];
                const W k = first+j;
                if (k < (W(1)<<48) ? gate_detail::euler(k) : inverse_gate::passes(k))
                    positions[(*used)++] = k;
            }
        }
        const U n = *used;
        for (blockIdx.x=0; blockIdx.x<n; ++blockIdx.x) {
            if (arm) join<true>(positions,data,control,out,records,audit);
            else join<false>(positions,data,control,out,records,audit);
        }
"""

MEMORY = r"""
enum Direction {cudaMemcpyHostToDevice, cudaMemcpyDeviceToHost};
template<class T> T* allocate(U n) { return new T[n]; }
void check(int result) { require(result==0,"host copy failed"); }
int cudaMemcpy(void* dest, const void* src, size_t n, Direction) {
    std::memcpy(dest,src,n);
    return 0;
}
int cudaMemset(void* dest, int c, size_t n) {
    std::memset(dest,c,n);
    return 0;
}
"""


def serial_source(folder, data, serial_gate=SERIAL_GATE):
    gate = data["gfn_progression_gate.cuh"].split("__global__ void gate")[0]
    gate = gate.replace("#include <cuda_runtime.h>", SERIAL)
    (folder/"gfn_progression_gate.cuh").write_text(gate+"} // namespace progression\n")
    body = data[UNIT]
    body = _replace(body, "if (threadIdx.x<count)", "for (U rank=0; rank<count; ++rank)")
    body = _replace(body, "const U lane = threadIdx.x;", "const U lane = 0;")
    body = body.replace("threadIdx.x", "rank").replace("+=threads", "++")
    body = _replace(body, "if (lane<119)", "for (U lane=0; lane<119; ++lane)")
    body = _replace(body, "if (first+lane<stop)", "for (U lane=0; first+lane<stop; ++lane)")
    body = body[:body.index("void check(cudaError_t")]+MEMORY+body[body.index("W fold("):]
    body = body[:body.index("        gate<<<")]+serial_gate+body[body.index("        Output result;"):]
    return body[:body.index("template<class Kernel>")]+"} // namespace\n"


def serial(folder, data, *, serial_gate=SERIAL_GATE, parse_group=group, setup=""):
    body = serial_source(folder, data, serial_gate)+"""
int main() {
    Screen screen;
""" + setup + """
    for (const auto& c : controls)
        screen.compare(c.bits,W(1)<<(c.bits-23),width,0,c);
}
"""
    source = folder/"trial.cpp"
    source.write_text(body)
    run(["clang++", "-std=c++17", "-O3", "-fsanitize=undefined", "-fno-sanitize-recover=all",
         source, "-o", folder/"trial"], check=True, timeout=20)
    answer = run([folder/"trial"], cwd=folder, stdout=PIPE, text=True, timeout=30, check=True)
    lines = iter(answer.stdout.splitlines())
    for bits in CONTROL_BITS:
        outcome, _ = parse_group(lines, bits, 1 << (bits-23), 8192, (0, 1))
        print("Serial audit", bits, *outcome[:4], f"{outcome[6]:016x}")
    assert next(lines, None) is None


def preflight(data, index):
    assert len({k for r in (0, 1) for _, k, _ in windows(r)}) == 32
    trial = configuration(index)
    assert set(data)==set(trial.files)
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, text in data.items():
            (folder/name).write_text(text)
        program = f"""
from gfn_discovery_grid_case import RUN
from gfn_discovery_grid_t4 import configuration
t=configuration(RUN)
assert t.files=={trial.files!r} and t.identity=={trial.identity!r}
assert t.build("g++-13", False)=={trial.build("g++-13", False)!r}
"""
        run([sys.executable, "-B", "-E", "-S", "-c", program], cwd=folder, timeout=10, check=True)
        (folder/"cuda_runtime.h").write_text(RUNTIME+HOST+BUILTINS)
        run(["/opt/homebrew/opt/llvm@22/bin/clang++", "-std=c++17", "-I", folder,
             "-x", "cuda", "--cuda-gpu-arch=sm_75", "-nocudainc", "-nocudalib",
             "-include", "cuda_runtime.h", "-fsyntax-only", folder/UNIT], check=True, timeout=30)
        serial(folder, data)
    print("Verified worker, Clang sm_75 syntax, and 14 serial control pairs")
