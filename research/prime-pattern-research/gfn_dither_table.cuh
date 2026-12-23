#pragma once

#include "gfn_dither_transform.cuh"

#if defined(__CUDACC__) || defined(__CUDA__)
#define TABLE_INLINE __device__ __forceinline__
#else
#define TABLE_INLINE inline
#endif

namespace dither_table {
using dither_transform::U;
#if !defined(__CUDACC__) && !defined(__CUDA__)
using dither_transform::uint2;
#endif
constexpr U q = 2130706433;
constexpr U n = 1u<<21;
constexpr U count = 256;
constexpr U proposals = 292;
constexpr U lanes = count/2;
constexpr U bin = (q-1)/65536;
static_assert(q == dither_transform::primes[0] && n == dither_transform::size);
static_assert(bin*65536+1 == q);

// Take the first 256 accepted field values. A failed sample must never
// replace a previous table or be consumed by a new transition.
inline bool select(const U (&draws)[proposals], U (&coefficients)[count]) {
    U filled = 0;
    U staged[count];
    for (U draw : draws) {
        const U x = draw>>1;
        if (x < q) staged[filled++] = x;
        if (filled==count) {
            for (U j=0; j<count; ++j) coefficients[j] = staged[j];
            return true;
        }
    }
    return false;
}

// Undo the packing of the first transform field. The cyclic tree uses
// root 1 at index zero, while the original table stores its modulus there.
TABLE_INLINE uint2 root(const uint2* roots, U index) {
    if (!index) return {1,2};
    if (index < 1024) return roots[index];
#if defined(__CUDA_ARCH__)
    const U level = 31-__clz(index);
#else
    const U level = 31-__builtin_clz(index);
#endif
    const U span = 1u<<level;
    const U base = 1u<<(9+4*((level-9)/4));
    const U width = span/base;
    const U column = index-span;
    return roots[span+(column%width)*base+column/width];
}

template<int Step>
TABLE_INLINE void stage(U* x, const uint2* roots, U block, U lane) {
    constexpr U distance = lanes>>Step;
    const U group = lane/distance;
    const U first = lane+group*distance;
    const uint2 w = root(roots,(block<<Step)+group);
    dither_transform::detail::butterfly<true,false>(x[first],x[first+distance],w,q);
}

TABLE_INLINE uint16_t bucket(U x) {
    const U y = dither_transform::detail::reduce(x,q);
    return uint16_t((y ? y-1 : 0)/bin);
}

#if defined(__CUDACC__) || defined(__CUDA__)
template<int Step>
TABLE_INLINE void levels(U* x, const uint2* roots) {
    __syncthreads();
    stage<Step>(x,roots,blockIdx.x,threadIdx.x);
    if constexpr (Step<7) levels<Step+1>(x,roots);
}

// Launch n/count blocks of lanes threads. The caller fixes the input, then
// provides count independent field elements, including the top coefficient.
__global__ void expand(const U* coefficients, const uint2* roots, uint16_t* output) {
    __shared__ U x[count];
    const U lane = threadIdx.x;
    x[lane] = coefficients[lane];
    x[lane+lanes] = coefficients[lane+lanes];
    levels<0>(x,roots);
    __syncthreads();
    const U i = blockIdx.x*count+lane;
    output[i] = bucket(x[lane]);
    output[i+lanes] = bucket(x[lane+lanes]);
}
#endif
} // namespace dither_table
#undef TABLE_INLINE
