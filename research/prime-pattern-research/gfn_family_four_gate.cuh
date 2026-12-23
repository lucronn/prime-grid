#pragma once

// Include the archived parity-grid headers (Position uses q = 1 + 2^22 k).
#include "gfn_progression_gate.cuh"

namespace four_gate {
using namespace progression;
constexpr U width = gate_detail::width;
constexpr U threads = width/32;
static_assert(width == 8192);

// Retain the measured split/stride schedule. The new inverse origin is
// -2^-24 mod p, a quarter of the incumbent -2^-22 mod p for each odd p.
inline std::vector<uint4> mask_rows() {
    auto rows = progression::mask_rows();
    for (auto& row : rows) {
        const U p = row.x;
        const U original = row.z % p;
        U changed = original;
        for (int i=0; i<2; ++i) changed = (changed+(changed&1)*p)/2;
        if (((W(changed)<<24)+1)%p) throw std::runtime_error("wrong fourth-power origin");
        row.z = row.z-original+changed;
    }
    return rows;
}

// One launch counts all passing positions, including over-capacity results.
// Keep q in 41..85 bits, the interval used for the archived Euler arithmetic.
inline void require_range(W start, U blocks) {
    if (!blocks || blocks > UINT32_MAX/width || start < (W(1)<<16)
            || start > (W(1)<<61)-W(blocks)*width)
        throw std::runtime_error("fourth-power gate range");
}

__device__ __forceinline__ bool passes(W t) {
    const W k = 4*t;
    // The inverse path permits doubled lazy squares only for q < 2^84.
    // Canonical multiplication also covers k < 2^48 and all 85-bit q.
    if (k < (W(1)<<48) || k >= (W(1)<<62)) return gate_detail::euler(k);
    return inverse_gate::passes(k);
}

struct Workspace {
    U struck[threads], kept;
    unsigned short offsets[width];
};
static_assert(sizeof(Workspace) == 17412);

// Launch exactly 256 threads per block after require_range(start, blocks).
// Supply all rows, a counts entry per block, and zero *used. If *used exceeds
// capacity the caller must discard the whole truncated list and replay.
__global__ void __launch_bounds__(threads,2) gate(
        const uint4* rows, U row_count, W start, U* counts, U* used, W* positions, U capacity) {
    __shared__ Workspace work;
    const W first = start+W(blockIdx.x)*width;
#ifdef FOUR_GATE_SERIAL
    constexpr U lane = 0, stride = 1;
#else
    const U lane = threadIdx.x;
    constexpr U stride = threads;
#endif
    for (U i=lane; i<threads; i+=stride) work.struck[i] = 0;
    if (!lane) work.kept = 0;
    __syncthreads();
    for (U i=lane; i<row_count; i+=stride) {
        const uint4 row = rows[i];
        for (U j=gate_detail::first_strike(row,first); j<width; j+=row.w)
            atomicOr(&work.struck[j>>5], 1u<<(j&31));
    }
    __syncthreads();
    for (U i=lane; i<threads; i+=stride) {
        U bits = ~work.struck[i];
        if (!bits) continue;
        U slot = atomicAdd(&work.kept,__popc(bits));
        while (bits) {
            work.offsets[slot++] = 32*i+__ffs(bits)-1;
            bits &= bits-1;
        }
    }
    __syncthreads();
    if (!lane) counts[blockIdx.x] = work.kept;
    for (U i=lane; i<work.kept; i+=stride) {
        const W t = first+work.offsets[i];
        if (passes(t)) {
            const U at = atomicAdd(used,1u);
            if (at<capacity) positions[at] = t;
        }
    }
}
} // namespace four_gate
