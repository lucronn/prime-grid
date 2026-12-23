#pragma once

#include <cuda_runtime.h>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <gfn_ring_kernel.cuh>
#include <gfn_discovery_direct_exit.cuh>

namespace shift_segment {
using pair_transform::Bank;
namespace kernels = pair_transform::detail;
static_assert(ring::blocks == 40 && ring::block_threads == 1024 && ring::shared_bytes == 65536);
static_assert(direct_exit::fields == pair_transform::fields && direct_exit::size == pair_transform::size);

// Input and output are the same field-major signed image. Work stays tiled.
struct Buffers {
    unsigned* input;
    unsigned* work;
    const Bank* roots;
    const uint16_t* draws;
};

inline void checked(cudaError_t status) {
    if (status != cudaSuccess) throw std::runtime_error(cudaGetErrorString(status));
}

inline void resources() {
    int ordinal = 0;
    cudaDeviceProp device{};
    checked(cudaGetDevice(&ordinal));
    checked(cudaGetDeviceProperties(&device, ordinal));
    if (device.major != 7 || device.minor != 5 || device.multiProcessorCount != ring::blocks ||
        !device.cooperativeLaunch || device.sharedMemPerBlockOptin < ring::shared_bytes)
        throw std::runtime_error("expected a cooperative 40-SM sm_75 device with 64 KiB opt-in");

    const auto verify = [](auto kernel, int lanes, int required, int dynamic) {
        if (dynamic)
            checked(cudaFuncSetAttribute(kernel, cudaFuncAttributeMaxDynamicSharedMemorySize, dynamic));
        cudaFuncAttributes attr{};
        checked(cudaFuncGetAttributes(&attr, kernel));
        int active = 0;
        checked(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&active, kernel, lanes, dynamic));
        if (attr.binaryVersion != 75 || attr.maxThreadsPerBlock < lanes || attr.localSizeBytes ||
            attr.numRegs <= 0 || attr.maxDynamicSharedSizeBytes < dynamic || active < required)
            throw std::runtime_error("shift kernel resource limit");
        if (dynamic && (attr.sharedSizeBytes || attr.numRegs > 64 || active != 1))
            throw std::runtime_error("cooperative kernel resource limit");
    };
    verify(kernels::columns<false>, 512, 2, 0);
    verify(kernels::middle, 256, 3, 0);
    verify(kernels::columns<true>, 512, 2, 0);
    verify(direct_exit::carry<1>, direct_exit::threads, 2, 0);
    verify(direct_exit::carry<3>, direct_exit::threads, 2, 0);
    verify(ring::pipeline<1>, ring::block_threads, 1, ring::shared_bytes);
    verify(ring::pipeline<3>, ring::block_threads, 1, ring::shared_bytes);
}

inline void validate(Buffers engine, const unsigned* multipliers, int count) {
    if (!engine.input || !engine.work || !engine.roots || !engine.draws || !multipliers || count <= 0)
        throw std::invalid_argument("incomplete shift slice");
    const auto a = reinterpret_cast<uintptr_t>(engine.input);
    const auto b = reinterpret_cast<uintptr_t>(engine.work);
    if ((a < b ? b-a : a-b) < pair_transform::words*sizeof(unsigned))
        throw std::invalid_argument("shift images overlap");
    for (int i = 0; i < count; ++i)
        if (multipliers[i] != 1 && multipliers[i] != 3)
            throw std::invalid_argument("unsupported shift multiplier");
}

// Both arms consume the same draw table for the complete slice. Each
// boundary uses the multiplier of the square that has just finished.
inline void enqueue(Buffers engine, const unsigned* multipliers, int count, bool cooperative) {
    const dim3 columns(256, pair_transform::fields);
    const dim3 rows(512, pair_transform::fields);
    void* args[] = {&engine.work, &engine.roots, &engine.draws};
    for (int i = 0; i < count; ++i) {
        if (!i || !cooperative) {
            kernels::columns<false><<<columns, 512>>>(engine.work, engine.input, engine.roots);
            checked(cudaGetLastError());
        }
        kernels::middle<<<rows, 256>>>(engine.work, engine.roots);
        checked(cudaGetLastError());
        if (cooperative && i+1 < count) {
            const auto kernel = multipliers[i] == 3 ? ring::pipeline<3> : ring::pipeline<1>;
            checked(cudaLaunchCooperativeKernel(reinterpret_cast<const void*>(kernel),
                    ring::blocks, ring::block_threads, args, ring::shared_bytes, nullptr));
        } else {
            kernels::columns<true><<<columns, 512>>>(engine.work, engine.work, engine.roots);
            checked(cudaGetLastError());
            if (multipliers[i] == 3)
                direct_exit::carry<3><<<direct_exit::blocks, direct_exit::threads>>>(
                    engine.work, engine.draws, engine.input);
            else
                direct_exit::carry<1><<<direct_exit::blocks, direct_exit::threads>>>(
                    engine.work, engine.draws, engine.input);
            checked(cudaGetLastError());
        }
    }
}

inline void advance(Buffers engine, const unsigned* multipliers, int count, bool cooperative) {
    validate(engine, multipliers, count);
    enqueue(engine, multipliers, count, cooperative);
}

struct Event {
    cudaEvent_t handle{};
    Event() { checked(cudaEventCreate(&handle)); }
    Event(const Event&) = delete;
    Event& operator=(const Event&) = delete;
    ~Event() { cudaEventDestroy(handle); }
};

// CUDA milliseconds per step. Copying a restored start and checking the
// final signed image belong outside this interval in both arms.
inline double measure(Buffers engine, const unsigned* multipliers, int count, bool cooperative) {
    validate(engine, multipliers, count);
    Event start, end;
    checked(cudaEventRecord(start.handle));
    enqueue(engine, multipliers, count, cooperative);
    checked(cudaEventRecord(end.handle));
    checked(cudaEventSynchronize(end.handle));
    float milliseconds = 0;
    checked(cudaEventElapsedTime(&milliseconds, start.handle, end.handle));
    if (!(milliseconds > 0) || !std::isfinite(milliseconds))
        throw std::runtime_error("invalid shift timing");
    return double(milliseconds)/count;
}
} // namespace shift_segment
