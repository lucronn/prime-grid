#pragma once


#include <cmath>
#include <cstdint>
#define __device__
#define __forceinline__ inline
inline float __ll2float_rn(long long x) {return float(x);}
inline int __float2int_rn(float x) {return int(std::nearbyint(x));}
inline float __frcp_rn(float x) {return 1.0f/x;}
inline uint64_t __umul64hi(uint64_t x,uint64_t y){return (__uint128_t(x)*y)>>64;}

#include <stdint.h>

// q = 2^23*k+1, 2^32 < q < 2^61. No primality assumption. Both public
// functions return canonical Montgomery residues with R = 2^64.
namespace quartet_tf {
using W = uint64_t;
using I = long long;

// x encodes a signed remainder in (-q,q). Estimate the nearest quotient
// for x*2^bits/q, then subtract that multiple of q exactly. Conversion of
// x and q, reciprocal and product each incur at most 2^-24 relative error.
// For bits<=20 the quotient error before rounding is below 0.251, so
// the corrected remainder is within 0.751q, even for a negative input.
// All shifts and products wrap as unsigned 64-bit integers.
__device__ __forceinline__ W advance(W x, W q, float scaled_inverse, unsigned bits) {
    const int multiple = __float2int_rn(__ll2float_rn(I(x))*scaled_inverse);
    return (x << bits) - W(multiple)*q;
}

__device__ __forceinline__ W canonical(W x, W q) {
    return I(x) < 0 ? x+q : x;
}

// Encode odd*2^shift in Montgomery form without a 128-bit division.
__device__ __forceinline__ W seed(W q, uint32_t odd, unsigned shift) {
    const float inverse = __frcp_rn(__ll2float_rn(I(q)));
    const float scale = inverse*1048576.0f;
    W x = odd;
    if (shift == 53 && odd < (1u << 29) && q > (W(1) << 46)) {
        // 17 + 5*20 = 64 + 53. The first 17 bits fit without reduction.
        x <<= 17;
        #pragma unroll
        for (int j=0; j<5; ++j) x = advance(x,q,scale,20);
    } else {
        unsigned bits = shift+64;
        while (bits >= 20) {
            x = advance(x,q,scale,20);
            bits -= 20;
        }
        if (bits) x = advance(x,q,inverse*float(1u<<bits),bits);
    }
    return canonical(x,q);
}
} // namespace quartet_tf

// Return (odd * 2^shift)^(2^22) * R mod q. Supports 0 <= shift <= 63.
__device__ __forceinline__ uint64_t tf_power(uint64_t k, uint32_t odd, uint32_t shift) {
    using quartet_tf::W;
    const W u = k << 23;
    const W q = u+1;
    const W inverse = 1-u+u*u;  // u^3 vanishes modulo R
    W x = quartet_tf::seed(q,odd,shift);
    #pragma unroll
    for (int j=0; j<22; ++j) {
        // m*q and x^2 have identical low words. Since x<2q and q<R/8,
        // 0 < q + (x^2-m*q)/R < 3q/2. Only the last step needs reduction.
        const W m = x*x*inverse;
        x = q + __umul64hi(x,x) - __umul64hi(m,q);
    }
    return x >= q ? x-q : x;
}

// Return -R mod q. In the large-factor bands R/q < 2^18, so the
// rounded estimate differs from R/q by less than one. The wrapped
// product is exactly the signed difference between multiple*q and R.
__device__ __forceinline__ uint64_t tf_minus_one(uint64_t k) {
    using quartet_tf::W;
    const W q = (k << 23)+1;
    if (q > (W(1)<<46)) {
        const float inverse = __frcp_rn(__ll2float_rn(quartet_tf::I(q)));
        const int multiple = __float2int_rn(inverse*0x1p64f);
        return quartet_tf::canonical(W(multiple)*q,q);
    }
    return q-quartet_tf::seed(q,1,0);
}
