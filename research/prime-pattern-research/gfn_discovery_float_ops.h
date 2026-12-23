#pragma once
#include "gfn_discovery_float_pack.h"
#include <cassert>
#include <cmath>

#if defined(__CUDACC__) || defined(__CUDA__)
#define FLOAT_INLINE __host__ __device__ __forceinline__
#else
#define FLOAT_INLINE inline
#endif

namespace float_ntt {
using I = int64_t;
using U = uint32_t;
constexpr float bias = 0x1.8p23f;

FLOAT_INLINE float fused(float x, float y, float z) {
#if defined(__CUDA_ARCH__)
    return __fmaf_rn(x,y,z);
#else
    return std::fma(x,y,z);
#endif
}

FLOAT_INLINE float signed_bias(float x) {
#if defined(__CUDA_ARCH__)
    return copysignf(0x1p23f,x);
#else
    return std::copysign(0x1p23f,x);
#endif
}

struct alignas(8) Field {
    float q, reciprocal;

    FLOAT_INLINE float fold(float a) const {
        const float k = fused(a,reciprocal,bias)-bias;
        return fused(-k,q,a);
    }
};

struct alignas(8) Root {
    float w, ratio;

    FLOAT_INLINE static Root from_ratio(float ratio, float q) {
        // |ratio-w/q| <= 2^-26. A single rounding on a unit grid
        // recovers w since q < 2^24 and |w| < 2^23.
        const float offset = q<0x1p23f ? bias : signed_bias(ratio);
        return {fused(ratio,q,offset)-offset,ratio};
    }

    template<bool Difference>
    FLOAT_INLINE float multiply(float x, float q) const {
        const float high = x*w;
        const float low = fused(x,w,-high);
        // An inverse difference can approach q. Rounding on the side
        // with unit grid spacing keeps the quotient integral at both signs.
        const float offset = Difference ? signed_bias(high) : bias;
        const float k = fused(x,ratio,offset)-offset;
        return fused(-k,q,high)+low;
    }
};

template<bool Inverse>
FLOAT_INLINE void butterfly(float& left, float& right, Root w, Field f, bool lazy) {
    const float a = left, b = right;
    if constexpr (Inverse) {
        left = f.fold(a+b);
        const float y = w.multiply<true>(b-a,f.q);
        right = lazy ? y : f.fold(y);
    } else {
        const float y = w.multiply<false>(b,f.q);
        left = lazy ? a+y : f.fold(a+y);
        right = lazy ? a-y : f.fold(a-y);
    }
}

// Keep the same 2^-32 Montgomery gain as the integer fields. The low
// signed digit of the correction uses q*(2-q) = 1 modulo 2^32.
FLOAT_INLINE int finish(I x, int q) {
    const int32_t k = int32_t(U(x)*(2u-U(q)));
    const I value = x-I(k)*q;
#if !defined(__CUDA_ARCH__)
    assert(U(value)==0);
#endif
    return int(value>>32);
}

FLOAT_INLINE void octet(float* digits, Root w, bool negative, Field f) {
    int x[8], wrapped[8]{};
    #pragma unroll
    for (int i=0; i<8; ++i) {
        x[i] = int(digits[i]);
        if (i>=4) {
            const float y = negative ? -digits[i] : digits[i];
            wrapped[i] = int(w.multiply<true>(y,f.q));
        }
    }
    I raw[8]{};
    #pragma unroll
    for (int i=0; i<8; ++i) {
        #pragma unroll
        for (int j=i; j<8; ++j) {
            const int factor = i==j ? 1 : 2;
            raw[(i+j)%8] += I(factor*x[i])*(i+j<8 ? x[j] : wrapped[j]);
        }
    }
    #pragma unroll
    for (int i=0; i<8; ++i) digits[i] = float(finish(raw[i],int(f.q)));
}

// At stride 256 the low and high halves of a warp access different rows.
// Each inner transform instead uses 256 consecutive threads for one row.
template<int Stride>
FLOAT_INLINE int address(int thread, int digit) {
    if constexpr (Stride==256)
        return float_pack::slot((thread>>4)&1,digit,thread/32,thread%16);
    // The slot's m nibble occupies bits 5..8 and is XORed into
    // bits 1..4. Interchanging m and l interchanges the two masks.
    const int base = (thread/32)*512+(thread/16)%2;
    if constexpr (Stride==16) return (base+2*(thread%16))^(34*digit);
    return (base+34*(thread%16))^(2*digit);
}
} // namespace float_ntt
