"""Check the complete stream probe and its six cooperative bodies with local Clang."""

from pathlib import Path
import re
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_ring_banks import EXTRA, KERNEL, RUNTIME, STUB, UNIT, WARP
from gfn_ring_stream_kernel import OPERATORS, UNIT as STREAM_UNIT, kernel_bodies
from gfn_ring_stream_t4 import Trial


# Only declarations are needed for the host side of the trial. The grid
# synchronization stub in STUB emits one ordinary block barrier in device PTX.
HOST = r"""
using cudaError_t = int;
using cudaEvent_t = void*;
constexpr int cudaSuccess=0, cudaFuncAttributeMaxDynamicSharedMemorySize=8;
enum cudaMemcpyKind { cudaMemcpyHostToDevice, cudaMemcpyDeviceToHost, cudaMemcpyDeviceToDevice };
struct cudaDeviceProp {
    char name[256];
    int major, minor, multiProcessorCount, cooperativeLaunch;
    size_t sharedMemPerBlockOptin;
};
struct cudaFuncAttributes {
    int binaryVersion, numRegs, maxThreadsPerBlock, maxDynamicSharedSizeBytes;
    size_t sharedSizeBytes, localSizeBytes;
};
const char* cudaGetErrorString(cudaError_t);
int cudaGetLastError();
int cudaGetDevice(int*);
int cudaGetDeviceProperties(cudaDeviceProp*,int);
int cudaDeviceGetPCIBusId(char*,int,int);
int cudaMalloc(void**,size_t);
int cudaMemset(void*,int,size_t);
int cudaMemcpy(void*,const void*,size_t,cudaMemcpyKind);
int cudaFree(void*);
int cudaEventCreate(cudaEvent_t*);
int cudaEventRecord(cudaEvent_t);
int cudaEventSynchronize(cudaEvent_t);
int cudaEventElapsedTime(float*,cudaEvent_t,cudaEvent_t);
int cudaEventDestroy(cudaEvent_t);
template<class F> int cudaFuncGetAttributes(cudaFuncAttributes*,F);
template<class F> int cudaFuncSetAttribute(F,int,int);
template<class F> int cudaOccupancyMaxActiveBlocksPerMultiprocessor(int*,F,int,size_t);
int cudaLaunchCooperativeKernel(const void*,dim3,dim3,void**,size_t,void*);
"""


def check(folder):
    data = Trial.payload()
    for name, source in data.items():
        (folder/name).write_text(source)
    (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA+OPERATORS+HOST)
    (folder/"cooperative_groups.h").write_text(STUB)
    flags = [flag for flag in Trial.build("g++-13", False) if flag.startswith("-D")]
    run(["/opt/homebrew/opt/llvm@22/bin/clang++", "-std=c++17", "-I", folder, "-x", "cuda",
         "--cuda-gpu-arch=sm_75", "-nocudainc", "-nocudalib", "-fsyntax-only", *flags,
         folder/"gfn_ring_probe.cu"], check=True, timeout=30)
    print("Full sm_75 host and device syntax passed")

    source = UNIT
    for arm in ("hinted", "normal"):
        source += STREAM_UNIT.replace(KERNEL, f"gfn_stream_{arm}.cuh").replace("ring::", arm+"::")
        source += f"""static_assert({arm}::blocks==40 && {arm}::block_threads==1024);
static_assert({arm}::shared_bytes==65536 && sizeof({arm}::ColumnBank)==5120);
"""
    expected = {(arm, m) for arm in ("ring", "hinted", "normal") for m in ("1", "3")}
    for name, body, ops in kernel_bodies(folder, source, *flags):
        if "pipeline" not in name:
            continue
        arm, multiplier = re.match(r"_ZN\d+(ring|hinted|normal)8pipelineILi([13])E", name).groups()
        expected.remove((arm, multiplier))
        named = tuple(body.count(f"barrier.sync {i}, 512;") for i in (1, 2))
        stream = tuple(ops[k] for k in ("ld.global.cs.u32", "st.global.cs.u32", "ld.global.cs.u16"))
        print(arm, multiplier, "PTX", sum(ops.values()), "named", named, "stream", stream)
        assert ops["bar.warp.sync"] == 1
        assert ops["bar.sync"] == (7 if arm == "ring" else 1)
        assert named == ((0, 0) if arm == "ring" else (3, 3))
        assert stream == ((54, 32, 2) if arm == "hinted" else (0, 0, 0))
    assert not expected, expected


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable preflight assertions")
    with TemporaryDirectory() as tmp:
        check(Path(tmp))
