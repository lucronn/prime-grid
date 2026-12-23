#pragma once
#include <stdint.h>

// Include after the original pair_refresh. The caller verifies and freezes
// its input, then validates both images against the same wide checkpoint.
#if defined(__CUDACC__) || defined(__CUDA__)
#define SKIP_BRIDGE_INLINE __device__ __forceinline__
#define SKIP_BRIDGE_DATA static __device__ __constant__
#else
#define SKIP_BRIDGE_INLINE inline
#define SKIP_BRIDGE_DATA inline constexpr
#endif

namespace skip_bridge {
using U = uint32_t;
using S = int32_t;
using I = int64_t;
constexpr U size = 1u << 21;
constexpr U threads = 256;
static_assert(pair_refresh::size == size && pair_refresh::fields == 11);

struct Row {
    U prime;
    S coefficient[7];
};

#include "gfn_skip_bridge_plan.h"

template<U N>
SKIP_BRIDGE_INLINE void convert_lane(const U* input, U* dst, uint8_t* parity, U i) {
    // For the last six fields, t[j] is the centered weight d/M_j mod q_j.
    // The final signed term subtracts the exact multiple of their product.
    S t[7];
    I sum = 0;
    #pragma unroll
    for (int j = 0; j < 6; ++j) {
        t[j] = pair_refresh::centered_weight(input[(j+5)*N+i],
                                             pair_refresh::primes[j+5],
                                             pair_refresh::factors[j]);
        sum += t[j];
    }
    t[6] = -S((sum+(I(1)<<29))>>30);
    // Each cofactor and the product are odd.
    parity[i] = uint8_t(U(sum+t[6])&1u);

    #pragma unroll
    for (int j = 0; j < 11; ++j) {
        const U p = rows[j].prime;
        I dot = 0;
        #pragma unroll
        for (int k = 0; k < 7; ++k)
            dot += I(t[k])*rows[j].coefficient[k];
        // The row includes 1/R. This reduction supplies the second 1/R.
        const S low = S(U(dot)*(2u-p));
        const I word = (dot>>32)-((I(low)*p)>>32);
        dst[j*N+i] = U(word);
    }
}

#if defined(__CUDACC__) || defined(__CUDA__)
__global__ void convert(const U* input, U* dst, uint8_t* parity) {
    const U i = blockIdx.x*threads+threadIdx.x;
    if (i < size) convert_lane<size>(input,dst,parity,i);
}
#endif
} // namespace skip_bridge

#undef SKIP_BRIDGE_INLINE
#undef SKIP_BRIDGE_DATA
