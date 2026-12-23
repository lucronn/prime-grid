#include "gfn_reuse_transform.cuh"
#pragma once

#include <cuda_runtime.h>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <stdexcept>
#include <utility>
#include <gfn_skipped_ring_kernel.cuh>
#include <gfn_discovery_direct_exit.cuh>

namespace negate_segment {
using folded_transform::Bank;
namespace kernels = folded_transform::detail;
static_assert(folded_ring::blocks == 40 && folded_ring::block_threads == 1024 && folded_ring::shared_bytes == 65536);
static_assert(direct_exit::fields == folded_transform::fields && direct_exit::size == folded_transform::size);

// Input and output are the same field-major signed image. Work stays tiled.
struct Buffers {
    unsigned* input;
    unsigned* work;
    const Bank* roots;
    const uint16_t* draws;
    // One byte per digit. Keep this owner across successive slices.
    uint8_t* parity;
    uint8_t* next;
};

inline void checked(cudaError_t status) {
    if (status != cudaSuccess) throw std::runtime_error(cudaGetErrorString(status));
}

inline void resources() {
    int ordinal = 0;
    cudaDeviceProp device{};
    checked(cudaGetDevice(&ordinal));
    checked(cudaGetDeviceProperties(&device, ordinal));
    if (device.major != 7 || device.minor != 5 || device.multiProcessorCount != folded_ring::blocks ||
        !device.cooperativeLaunch || device.sharedMemPerBlockOptin < folded_ring::shared_bytes)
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
    verify(reuse_transform::detail::negate, 256, 3, 0);
    verify(kernels::columns<true>, 512, 2, 0);
    verify(direct_exit::carry<1>, direct_exit::threads, 2, 0);
    verify(direct_exit::carry<3>, direct_exit::threads, 2, 0);
    verify(column_entry::s1(), folded_ring::block_threads, 1, folded_ring::shared_bytes);
    verify(column_entry::s3(), folded_ring::block_threads, 1, folded_ring::shared_bytes);
}


inline void validate(const Buffers& engine, const unsigned* multipliers, int count) {
    if (!multipliers || count <= 0)
        throw std::invalid_argument("incomplete parity slice");
    struct Region { uintptr_t first, last; };
    const auto region = [](const auto* pointer, size_t elements) {
        const auto first = reinterpret_cast<uintptr_t>(pointer);
        const auto extent = elements*sizeof(*pointer)-1;
        if (!first || first % alignof(decltype(*pointer)) || first > UINTPTR_MAX-extent)
            throw std::invalid_argument("invalid parity buffer");
        return Region{first, first+extent};
    };
    const Region buffers[] = {
        region(engine.input, folded_transform::words),
        region(engine.work, folded_transform::words),
        region(engine.roots, folded_transform::fields),
        region(engine.draws, folded_transform::size),
        region(engine.parity, folded_transform::size),
        region(engine.next, folded_transform::size)
    };
    for (size_t i = 0; i < std::size(buffers); ++i)
        for (size_t j = 0; j < i; ++j)
            if (buffers[i].first <= buffers[j].last && buffers[j].first <= buffers[i].last)
                throw std::invalid_argument("overlapping parity buffers");
    for (int i = 0; i < count; ++i)
        if (multipliers[i] != 1 && multipliers[i] != 3)
            throw std::invalid_argument("unsupported parity multiplier");
}

// Both arms consume the same draw table for the complete slice. Each
// boundary uses the multiplier of the square that has just finished.
inline void enqueue(Buffers& engine, const unsigned* multipliers, int count, bool cooperative) {
    const dim3 columns(256, folded_transform::fields);
    const dim3 rows(512, folded_transform::fields);
    void* args[] = {&engine.work, &engine.roots, &engine.draws, &engine.parity, &engine.next};
    for (int i = 0; i < count; ++i) {
        if (!i || !cooperative) {
            kernels::columns<false><<<columns, 512>>>(engine.work, engine.input, engine.roots);
            checked(cudaGetLastError());
        }
        reuse_transform::detail::negate<<<rows, 256>>>(engine.work, engine.roots);
        checked(cudaGetLastError());
        if (cooperative && i+1 < count) {
            const auto kernel = multipliers[i] == 3 ? column_entry::s3() : column_entry::s1();
            checked(cudaLaunchCooperativeKernel(reinterpret_cast<const void*>(kernel),
                    folded_ring::blocks, folded_ring::block_threads, args, folded_ring::shared_bytes, nullptr));
        } else {
            kernels::columns<true><<<columns, 512>>>(engine.work, engine.work, engine.roots);
            checked(cudaGetLastError());
            if (multipliers[i] == 3)
                direct_exit::carry<3><<<direct_exit::blocks, direct_exit::threads>>>(
                    engine.work, engine.draws, engine.input, engine.parity, engine.next);
            else
                direct_exit::carry<1><<<direct_exit::blocks, direct_exit::threads>>>(
                    engine.work, engine.draws, engine.input, engine.parity, engine.next);
            checked(cudaGetLastError());
        }
        // CUDA copies the pointer values on launch. All consumers use the same stream.
        std::swap(engine.parity, engine.next);
    }
}

inline void advance(Buffers& engine, const unsigned* multipliers, int count, bool cooperative) {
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
inline double measure(Buffers& engine, const unsigned* multipliers, int count, bool cooperative) {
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
} // namespace negate_segment
