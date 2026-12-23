#pragma once

#include <cuda_runtime.h>
#include <stdexcept>
#include <vector>
#include "gfn_progression.cuh"

namespace progression {

namespace gate_detail {
constexpr U width = 8192;

// For odd p the reciprocal is floor(2^32/p). The quotient estimate
// for a 32-bit input is exact or one low, so one subtraction suffices.
__device__ __forceinline__ U reduce(U x, U p, U reciprocal) {
    const U r = x-__umulhi(x,reciprocal)*p;
    return r < p ? r : r-p;
}

__device__ __forceinline__ U first_strike(uint4 row, W first) {
    const U p = row.x;
    const U low = reduce(U(first),p,row.y);
    const U high = reduce(U(first >> 32),p,row.y);
    const U radix = 0u-row.y*p;  // 2^32 mod p
    // Reduce the high limb before multiplying. Even at k = 2^62-1
    // the sum is at most (p-1)*p < 2^26.
    const U base = reduce(low+high*radix,p,row.y);
    const U origin = reduce(row.z,p,row.y);
    return row.z+(base > origin ? p : 0)-base;
}

__device__ __forceinline__ bool euler(W k) {
    const Position position(k);
    // Encode 2^32 in Montgomery form. Eighteen squarings give
    // 2^(2^23), whose kth power is 2^((q-1)/2) for q = 1 + 2^24 k.
    Digits base = position.multiply(Digits(Big(1) << 32),position.scale);
    #pragma unroll 1
    for (int i=0; i<18; ++i) base = position.multiply(base,base);
    Digits value = base;
    for (int bit=62-__clzll(k); bit>=0; --bit) {
        value = position.multiply(value,value);
        if ((k >> bit)&1) value = position.multiply(value,base);
    }
    return value.value() == position.one.value();
}
} // namespace gate_detail

// Row fields are prime, reciprocal, split origin and stride. Split each
// inverse residue class into progressions of at most eight strikes per block.
inline std::vector<uint4> mask_rows() {
    std::vector<uint4> rows;
    for (U p=3; p<gate_detail::width; p+=2) {
        bool prime = true;
        for (U d=3; d*d<=p; d+=2) {
            if (p%d == 0) {
                prime = false;
                break;
            }
        }
        if (!prime) continue;
        U origin = p-1;
        for (int i=0; i<24; ++i) origin = (origin+(origin&1)*p)/2;
        if (((W(origin) << 24)+1)%p) throw std::runtime_error("invalid mask origin");
        const U parts = (gate_detail::width+8*p-1)/(8*p);
        for (U i=0; i<parts; ++i)
            rows.push_back(make_uint4(p,UINT32_MAX/p,origin+i*p,parts*p));
    }
    if (rows.size() != 2696) throw std::runtime_error("incomplete progression mask");
    return rows;
}

// Launch 256 threads per contiguous 8192 k, with 41..86-bit q. counts
// records the mask survivors per block. Zero *used before launch and
// replay on overflow: it counts every Euler pass even beyond capacity.
__global__ void gate(const uint4* rows, U row_count, W start, U* counts,
                     U* used, W* positions, U capacity) {
    constexpr U width = gate_detail::width;
    __shared__ U struck[width/32], kept;
    __shared__ unsigned short offsets[width];
    const U lane = threadIdx.x;
    const W first = start+W(blockIdx.x)*width;
    struck[lane] = 0;
    if (lane == 0) kept = 0;
    __syncthreads();
    for (U i=lane; i<row_count; i+=256) {
        const uint4 row = rows[i];
        for (U j=gate_detail::first_strike(row,first); j<width; j+=row.w)
            atomicOr(&struck[j >> 5],1u << (j&31));
    }
    __syncthreads();
    U bits = ~struck[lane];
    if (bits) {
        U slot = atomicAdd(&kept,__popc(bits));
        while (bits) {
            offsets[slot++] = 32*lane+__ffs(bits)-1;
            bits &= bits-1;
        }
    }
    __syncthreads();
    if (lane == 0) counts[blockIdx.x] = kept;
    for (U i=lane; i<kept; i+=256) {
        const W k = first+offsets[i];
        if (gate_detail::euler(k)) {
            const U index = atomicAdd(used,1u);
            if (index < capacity) positions[index] = k;
        }
    }
}

} // namespace progression
