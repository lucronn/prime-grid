#pragma once

#include <stdint.h>

#if defined(__CUDACC__) || defined(__CUDA__)
#include <cuda_runtime.h>
#define DITHER_REFRESH_INLINE __device__ __forceinline__
#define DITHER_REFRESH_DATA static __device__ __constant__
#else
#define DITHER_REFRESH_INLINE inline
#define DITHER_REFRESH_DATA inline constexpr
#endif

namespace dither_refresh {
using U = uint32_t;
using S = int32_t;
using W = uint64_t;
using I = int64_t;
constexpr U size = 1u << 21;
constexpr U threads = 256;
constexpr U halo = 8; // align the field reads and writes to eight words
constexpr U stride = threads-halo;
constexpr int fields = 11;

#include "gfn_refresh_plan.h"

// The input word represents d/R^2. A Montgomery reduction with the
// constant R^3/M leaves the centered CRT weight d/M in this field.
DITHER_REFRESH_INLINE S centered_weight(U x, U q, U factor) {
    const W product = W(x)*factor;
    const S low = S(U(product)*(2u-q));
    const S weight = S(product >> 32)-S((I(low)*q) >> 32);
    // q < 2^30 and x,factor < q bound the raw value in (-q/2,3q/4).
    return weight > S(q/2) ? weight-S(q) : weight;
}

// Six narrow fields suffice for a verified signed digit. With P their
// product, d = sum(t_j M_j) - k P. Replacing q_j by 2^30 in sum(t_j/q_j)
// changes the sum by < .235, so rounding still recovers the exact k.
DITHER_REFRESH_INLINE S outgoing(const U *words, uint16_t draw) {
    I sum = 0;
    W fixed = W(draw) << 36;
    #pragma unroll
    for (int j = 0; j < 6; ++j) {
        const S t = centered_weight(words[j+2], primes[j+2], factors[j]);
        sum += t;
        fixed += W(t)*projection[j];
    }
    const I k = (sum+(I(1)<<29)) >> 30;
    fixed -= W(k)*product_projection;
    // The dot is accumulated modulo 2^64. Its true signed value divided
    // by 2^52 lies in [-2,2), so its floor is a signed two-bit number.
    return S(((fixed >> 52)+2)&3)-2;
}

// Each stored lane uses one predecessor. Host checks visit lanes in
// increasing order to make that predecessor available after the barrier.
template<U N>
DITHER_REFRESH_INLINE void refresh_lane(const U* input, const uint8_t* parity,
        const uint16_t* draws, U* output, uint8_t* next, U block, U lane, S* shared) {
    static_assert(N && !(N & (N-1)));
    const U position = block*stride+lane-halo;
    const U i = position & (N-1);
    U words[fields];
    #pragma unroll
    for (int j = 0; j < fields; ++j) words[j] = input[j*N+i];
    const S h = outgoing(words, draws[i]);
    shared[lane] = h;
#if defined(__CUDACC__) || defined(__CUDA__)
    __syncthreads();
#endif
    if (lane < halo || position >= N) return;

    const S incoming = i ? shared[lane-1] : -shared[lane-1];
    next[i] = uint8_t(parity[i] ^ (U(incoming)&1));
    const int slot = 5*(h+2)+(incoming+2);
    #pragma unroll
    for (int j = 0; j < fields; ++j) {
        // Add (incoming-B*h)/R^2 in one field. Both addends are canonical.
        const U value = words[j]+adjustment[slot][j];
        output[j*N+i] = value < primes[j] ? value : value-primes[j];
    }
}

#if defined(__CUDACC__) || defined(__CUDA__)
__global__ void refresh(const U* __restrict__ input, const uint8_t* __restrict__ parity,
        const uint16_t* __restrict__ draws, U* __restrict__ output, uint8_t* __restrict__ next) {
    __shared__ S shared[threads];
    refresh_lane<size>(input, parity, draws, output, next, blockIdx.x, threadIdx.x, shared);
}

// The caller verifies and freezes the input before drawing the table.
// Use separate output buffers and check launch errors in the controller.
inline void launch(const U* input, const uint8_t* parity, const uint16_t* draws,
                   U* output, uint8_t* next) {
    refresh<<<(size+stride-1)/stride,threads>>>(input, parity, draws, output, next);
}
#endif
} // namespace dither_refresh

#undef DITHER_REFRESH_INLINE
#undef DITHER_REFRESH_DATA
