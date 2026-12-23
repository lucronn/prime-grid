"""Check full shift slices with Clang CUDA stubs, recording actual host launches."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_discovery_direct_kernel import EXTRA, RUNTIME, SHUFFLE, STUB, WARP
from gfn_discovery_shift_slice import sources
from gfn_ring_stream_preflight import HOST


CLANG = "/opt/homebrew/opt/llvm@22/bin/clang++"
HEADER = "gfn_discovery_shift_segment.cuh"


# Compile the CUDA call syntax itself. Clang's SDK-free host target routes
# normal launches through cudaConfigureCall, cudaSetupArgument and cudaLaunch.
RECORDER = r"""
#include <gfn_discovery_shift_segment.cuh>
#include <cassert>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>
using namespace shift_segment;
namespace {
Buffers image{reinterpret_cast<unsigned*>(0x10000000u), reinterpret_cast<unsigned*>(0x20000000u),
              reinterpret_cast<const Bank*>(0x30000000u), reinterpret_cast<const uint16_t*>(0x40000000u)};
const void* const functions[] = {
    reinterpret_cast<const void*>(kernels::columns<false>),
    reinterpret_cast<const void*>(kernels::middle),
    reinterpret_cast<const void*>(kernels::columns<true>),
    reinterpret_cast<const void*>(direct_exit::carry<1>),
    reinterpret_cast<const void*>(direct_exit::carry<3>),
    reinterpret_cast<const void*>(ring::pipeline<1>),
    reinterpret_cast<const void*>(ring::pipeline<3>)
};
constexpr int lanes[] = {512, 256, 512, 256, 256, 1024, 1024};
constexpr int resident[] = {2, 3, 2, 2, 2, 1, 1};
bool opted[7] = {}, queried[7] = {}, short_grid = false, fail_launch = false;
int events = 0, trials = 0, launches = 0;
std::string trace;
dim3 grid, block;
std::vector<const void*> args;

int role(const void* kernel) {
    for (int i = 0; i < 7; ++i)
        if (functions[i] == kernel) return i;
    throw std::runtime_error("unrecognized launch");
}

template<class F>
void reject(F action) {
    try {
        action();
    } catch (const std::exception&) {
        assert(events == 0);
        return;
    }
    throw std::runtime_error("missed invalid case");
}
}

const char* cudaGetErrorString(cudaError_t) { return "simulated launch failure"; }
int cudaGetLastError() { return fail_launch; }
int cudaGetDevice(int* ordinal) { *ordinal = 0; return 0; }
int cudaGetDeviceProperties(cudaDeviceProp* device, int ordinal) {
    assert(ordinal == 0);
    device->major = 7;
    device->minor = 5;
    device->multiProcessorCount = 40;
    device->cooperativeLaunch = 1;
    device->sharedMemPerBlockOptin = 65536;
    return 0;
}
template<class F> int cudaFuncSetAttribute(F f, int key, int bytes) {
    const int id = role(reinterpret_cast<const void*>(f));
    assert(id >= 5 && key == cudaFuncAttributeMaxDynamicSharedMemorySize && bytes == 65536);
    opted[id] = true;
    return 0;
}
template<class F> int cudaFuncGetAttributes(cudaFuncAttributes* a, F f) {
    const int id = role(reinterpret_cast<const void*>(f));
    a->binaryVersion = 75;
    a->maxThreadsPerBlock = lanes[id];
    a->numRegs = 64;
    a->maxDynamicSharedSizeBytes = opted[id] ? 65536 : 0;
    return 0;
}
template<class F> int cudaOccupancyMaxActiveBlocksPerMultiprocessor(int* n, F f, int threads, size_t bytes) {
    const int id = role(reinterpret_cast<const void*>(f));
    assert(threads == lanes[id] && bytes == (id >= 5 ? 65536 : 0) && opted[id] == (id >= 5));
    queried[id] = true;
    *n = short_grid && id == 6 ? 0 : resident[id];
    return 0;
}
int cudaConfigureCall(dim3 g, dim3 b, size_t bytes, void* stream) {
    assert(!bytes && !stream && args.empty());
    grid = g;
    block = b;
    return 0;
}
extern "C" int cudaSetupArgument(void* value, size_t size, size_t offset) {
    assert(size == sizeof(void*) && offset == size*args.size());
    const void* address;
    std::memcpy(&address, value, size);
    args.push_back(address);
    return 0;
}
extern "C" int cudaLaunch(const void* kernel) {
    const int id = role(kernel);
    assert(id < 5 && queried[id]);
    assert(grid.x == (id >= 3 ? 8257 : id == 1 ? 512 : 256));
    assert(grid.y == (id >= 3 ? 1 : 11) && grid.z == 1);
    assert(block.x == lanes[id] && block.y == 1 && block.z == 1);
    assert(args.size() == (id == 1 ? 2 : 3) && args[0] == image.work);
    if (id == 0) assert(args[1] == image.input && args[2] == image.roots);
    if (id == 1) assert(args[1] == image.roots);
    if (id == 2) assert(args[1] == image.work && args[2] == image.roots);
    if (id >= 3) assert(args[1] == image.draws && args[2] == image.input);
    args.clear();
    trace += "FMI13"[id];
    return 0;
}
int cudaLaunchCooperativeKernel(const void* kernel, dim3 g, dim3 b, void** a, size_t bytes, void* stream) {
    const int id = role(kernel);
    assert(id >= 5 && queried[id] && opted[id] && !stream && bytes == 65536);
    assert(g.x == 40 && b.x == 1024 && g.y == 1 && g.z == 1 && b.y == 1 && b.z == 1);
    assert(*static_cast<unsigned**>(a[0]) == image.work);
    assert(*static_cast<const Bank**>(a[1]) == image.roots);
    assert(*static_cast<const uint16_t**>(a[2]) == image.draws);
    trace += id == 5 ? 'a' : 'b';
    return 0;
}
int cudaEventCreate(cudaEvent_t* event) {
    *event = reinterpret_cast<void*>(uintptr_t(++events));
    return 0;
}
int cudaEventRecord(cudaEvent_t e) { trace += uintptr_t(e) == 1 ? '[' : ']'; return 0; }
int cudaEventSynchronize(cudaEvent_t e) { assert(uintptr_t(e) == 2); trace += '!'; return 0; }
int cudaEventElapsedTime(float* ms, cudaEvent_t a, cudaEvent_t b) {
    assert(uintptr_t(a) == 1 && uintptr_t(b) == 2 && trace.back() == '!');
    *ms = 33.f;
    return 0;
}
int cudaEventDestroy(cudaEvent_t e) { assert(uintptr_t(e) == unsigned(events--)); return 0; }

int main() {
    short_grid = true;
    reject(resources);
    short_grid = false;
    resources();
    for (bool q : queried) assert(q);
    unsigned bits[66] = {1, 3};
    reject([&] { measure(image, bits, 0, true); });
    reject([&] { measure(image, bits, 3, false); });
    auto overlap = image;
    overlap.work = image.input;
    reject([&] { measure(overlap, bits, 1, true); });
    assert(trace.empty());
    fail_launch = true;
    reject([&] { measure(image, bits, 2, true); });
    assert(trace == "[F");
    fail_launch = false;
    for (int n : {1, 2, 32, 33, 64, 66}) {
        for (int mode = 0; mode < 4; ++mode) {
            for (int i = 0; i < n; ++i)
                bits[i] = mode < 2 ? 1+2*mode : 1+2*((i+mode)%2);
            for (bool fused : {false, true}) {
                std::string expected;
                for (int i = 0; i < n; ++i) {
                    if (!fused || i == 0) expected += 'F';
                    expected += 'M';
                    if (!fused || i == n-1) expected += bits[i] == 3 ? "I3" : "I1";
                    else expected += bits[i] == 3 ? 'b' : 'a';
                }
                trace.clear();
                advance(image, bits, n, fused);
                assert(trace == expected);
                trace.clear();
                const double ms = measure(image, bits, n, fused);
                assert(trace == "["+expected+"]!" && ms == 33./n && events == 0);
                ++trials;
                launches += 2*int(expected.size());
            }
        }
    }
    std::printf("Matched timed/untimed schedules %d, recorded launches %d, rejected controls 5\n",
                trials, launches);
}
"""


def check(point, folder):
    data = sources(point)
    for name, body in data.items():
        (folder/name).write_text(body)
    (folder/HEADER).write_text(Path(__file__).with_name(HEADER).read_text())
    (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA+SHUFFLE+HOST)
    (folder/"cooperative_groups.h").write_text(STUB)
    command = [CLANG, "-std=c++17", "-I", str(folder), "-x", "cuda", "--cuda-gpu-arch=sm_75",
               "-nocudainc", "-nocudalib"]
    print("Checking", point, flush=True)
    run([*command, "-fsyntax-only", "-"], cwd=folder, input=RECORDER, text=True, check=True, timeout=20)
    run([*command, "--cuda-host-only", "-c", "-", "-o", "launch.o"], cwd=folder, input=RECORDER,
        text=True, check=True, timeout=20)
    run(["/usr/bin/clang++", "launch.o", "-o", "launch"], cwd=folder, check=True, timeout=20)
    run([folder/"launch"], cwd=folder, check=True, timeout=5)


if __name__ == "__main__":
    for point in ("low", "high"):
        with TemporaryDirectory() as tmp:
            check(point, Path(tmp))
