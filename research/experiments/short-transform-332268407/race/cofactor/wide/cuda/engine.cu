#include <cuda_runtime.h>
#include "common.hpp"
#include "power.cuh"

// For each odd sieve prime s, reciprocal = floor(2^32 / s).
// The approximate quotient is either exact or one too small.
static __device__ __forceinline__ U reduce32(U value, U s, U reciprocal) {
    const U remainder = value - __umulhi(value, reciprocal) * s;
    return remainder >= s ? remainder - s : remainder;
}

__global__ void screen(const Block* blocks, const Strike* strikes, U nstrikes,
                       U p, U* counts, W* hits, U* nhits, Sample* checks) {
    static_assert(width == 256 * 32, "one bitmap word per thread");
    const U lane = threadIdx.x;
    const Block block = blocks[blockIdx.x];
    const U m = U(block.packed >> 32);
    const U length = U(block.packed);
    __shared__ U marked[width / 32];
    __shared__ unsigned short offsets[width];
    __shared__ U used;
    marked[lane] = 0;
    if (lane == 0) used = 0;
    __syncthreads();

    // r = start + wheel*j and q = 2*p*m*r + 1. Both sieves use
    // the same start remainder and the offset shift depends only on m,s.
    const Strike* table = strikes + (m - 1) * nstrikes;
    const U high = U(block.start >> 32);
    for (U i = lane; i < nstrikes; i += blockDim.x) {
        const Strike row = table[i];
        const U s = row.x & 65535u;
        const U inverseWheel = row.x >> 16;
        const U radix = 0u - row.y * s;
        const U low = reduce32(U(block.start), s, row.y);
        const U remainder = reduce32(low + high * radix, s, row.y);
        U offset = reduce32((s - remainder) * inverseWheel, s, row.y);
        const U first = (row.w & 65535u) * s;
        const U stride = (row.w >> 16) * s;
        for (U j = first + offset; j < length; j += stride)
            atomicOr(&marked[j >> 5], 1u << (j & 31));

        // A prime dividing 2*p*m can only strike r.
        if (row.z == 0xffffffffu) continue;
        offset += row.z;
        if (offset >= s) offset -= s;
        for (U j = first + offset; j < length; j += stride)
            atomicOr(&marked[j >> 5], 1u << (j & 31));
    }
    __syncthreads();

    // Compact before the long residue loop so the warps stay full.
    const U base = lane * 32;
    U mask = ~marked[lane];
    if (base >= length) mask = 0;
    else if (base + 32 > length) mask &= (1u << (length - base)) - 1;
    if (mask) {
        U pos = atomicAdd(&used, __popc(mask));
        do {
            offsets[pos++] = static_cast<unsigned short>(base + __ffs(mask) - 1);
            mask &= mask - 1;
        } while (mask);
    }
    __syncthreads();

    const U survivors = used;
    if (lane == 0) counts[blockIdx.x] = survivors;
    for (U i = lane; i < survivors; i += blockDim.x) {
        const W k = (block.start + wheel * U(offsets[i])) * m;
        const ulonglong2 value = residue(p, k);
        if (value.x == 1 && value.y == 0) {
            const U pos = atomicAdd(nhits, 1u);
            if (pos < 128) hits[pos] = k;
        }
        if (checks) checks[W(blockIdx.x) * width + i] = Sample{k, value.x, value.y};
    }
}

__global__ void exceptions(const W* ks, U n, U p, Sample* results) {
    const U i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    const W k = ks[i];
    const ulonglong2 value = residue(p, k);
    results[i] = Sample{k, value.x, value.y};
}
