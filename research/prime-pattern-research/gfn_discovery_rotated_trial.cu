// Matched sm_75 timings of two different known-composite powers.
#include <cuda_runtime.h>
#include <cooperative_groups.h>
#include <algorithm>
#include <cerrno>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdint.h>
#include <cstdio>
#include <cstdlib>
#include <dlfcn.h>
#include <iterator>
#include <memory>
#include <stdexcept>
#include <sys/random.h>
#include <utility>
#include <vector>
#if !defined(__CUDA_ARCH__)
#include <gmpxx.h>
#endif

namespace timing {
using U = unsigned;
constexpr int n = 1<<21;
constexpr int warm = 28, mixed = 1584, plain = 1537;
constexpr int pairs = 6;
constexpr int words = 11*n;
constexpr int bytes = words*sizeof(U);
constexpr char order[pairs][3] = {"KB","BK","BK","KB","KB","BK"};

void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}
void check(cudaError_t status) {
    require(status==cudaSuccess,cudaGetErrorString(status));
}

#include "gfn_warp_sensor.cuh"

double clock_ms() {
    using Clock = std::chrono::steady_clock;
    static const auto origin = Clock::now();
    return std::chrono::duration<double,std::milli>(Clock::now()-origin).count();
}

template<class Function>
double elapsed(Function operation) {
    check(cudaDeviceSynchronize());
    const double begin = clock_ms();
    operation();
    check(cudaDeviceSynchronize());
    return clock_ms()-begin;
}

template<class T>
struct Buffer {
    T* ptr = nullptr;
    explicit Buffer(size_t count) {
        check(cudaMalloc(reinterpret_cast<void**>(&ptr),count*sizeof(T)));
    }
    ~Buffer() { cudaFree(ptr); }
    Buffer(const Buffer&) = delete;
    Buffer& operator=(const Buffer&) = delete;
};

struct State {
    Buffer<U> image{words};
    Buffer<uint8_t> bits{n};
};

struct Scratch {
    State live;
    Buffer<U> work{words}, wide{12*n}, alarm{1};
    Buffer<uint8_t> other{n};
    Buffer<uint16_t> draws{n};
};

using Draws = std::vector<uint16_t>;

void generate(Draws& table) {
    auto* out = reinterpret_cast<uint8_t*>(table.data());
    size_t left = table.size()*sizeof(uint16_t);
    while (left) {
        const auto count = getrandom(out,left,0);
        if (count<0 && errno==EINTR) continue;
        require(count>0,"draw generation");
        out += count;
        left -= size_t(count);
    }
    for (auto& draw : table) draw = (draw&65528u)|4u;
}
} // namespace timing

namespace control {
#include "incumbent.h"
#include "gfn_discovery_rotated_arm.cuh"
}
namespace proposal {
#include "fourth.h"
#include "gfn_discovery_rotated_arm.cuh"
}

int main() {
    using namespace timing;
    try {
        Scratch shared;
        Draws table(n);
        control::Arm k('K',shared);
        proposal::Arm b('B',shared);
        generate(table);
        k.start(table);
        b.start(table);
        k.faults();
        b.faults();
        GpuSensor sensor;
        for (int r=0; r<pairs; ++r) {
            const double ms = elapsed([&] { generate(table); });
            std::printf("DRAW %d %.6f\n",r,ms);
            for (int slot=0; slot<2; ++slot) {
                sensor.sample(r,slot);
                if (order[r][slot]=='K') k.run(r,table);
                else b.run(r,table);
            }
            sensor.sample(r,2);
        }
        k.verify();
        b.verify();
        std::puts("PASS ROTATED PAIR");
    } catch (const std::exception& error) {
        std::fprintf(stderr,"%s\n",error.what());
        return 1;
    }
}
