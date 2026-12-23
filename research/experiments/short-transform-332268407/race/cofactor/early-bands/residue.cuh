#pragma once
#include "common.hpp"
#include "mersenne_tf28.cuh"

// 2^28 <= p < 2^30 - 83, 1 <= k, q = 2pk+1 < 2^64.
// For each prefix u of p+64 keep x = 2^(64-u) mod q in [0,q).
// Each step cancels the low 64 bits by subtraction, then divides by
// 2 for an odd prefix. Use the half of q rounded up to avoid overflow.
__device__ __forceinline__ ulonglong2 inverse64(U p, W k) {
    const W q = W(2*p)*k+1;
    W inv = (3*q)^W(2);
    #pragma unroll
    for (int j=0; j<4; ++j) inv *= 2-q*inv;
    const U code = p+64;
    int left = 26-__clz(code);
    W x = W(1) << (64-(code >> left));
    if (x>=q) x%=q;
    for (int i=left-1; i>=0; --i) {
        W m = x*x*inv;
        W a = __umul64hi(x,x);
        W b = __umul64hi(m,q);
        x = a-b+(a<b ? q : 0);
        if ((code>>i)&1) x = (x>>1)+((x&1) ? (q>>1)+1 : 0);
    }
    return make_ulonglong2(U(x),x>>32);
}

// For the two real exponents the 28-bit kernel seeds with a power
// <= 2^43. Use that implementation only in the upper bands.
template<int Mode>
__device__ __forceinline__ ulonglong2 power(U p, W k) {
    if constexpr (Mode==0) return inverse_power28(p,k);
    if constexpr (Mode==1) return inverse64(p,k);
    if constexpr (Mode==2) return inverse_power28(500000009,k);
    if constexpr (Mode==3) return inverse_power28(339589931,k);
    if constexpr (Mode==4) return inverse64(500000009,k);
    if constexpr (Mode==5) return inverse64(339589931,k);
}
