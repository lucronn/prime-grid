#pragma once

#include "quartet_tf_power.cuh"

// q = 10*2^20*k+1, 2^44 < q < 2^62. All powers carry a factor R=2^64.
// Inputs below 2q give a*b/R < 4q^2/R < q, keeping outputs in (0,2q).
__device__ __forceinline__ uint64_t phi_product(uint64_t a, uint64_t b,
                                                uint64_t inverse, uint64_t q) {
    const uint64_t correction = a*b*inverse;
    return q + __umul64hi(a,b) - __umul64hi(correction,q);
}

// Large odd parts are still smaller than the minimum q. Advance them
// by 64+shift binary places, using the same signed reduction as seed().
__device__ __forceinline__ uint64_t phi_seed(uint64_t q, uint64_t odd, uint32_t shift) {
    if (odd <= UINT32_MAX) return quartet_tf::seed(q,uint32_t(odd),shift);
    const float inverse = __frcp_rn(__ll2float_rn(quartet_tf::I(q)));
    unsigned bits = shift+64;
    uint64_t value = odd;
    while (bits >= 20) {
        value = quartet_tf::advance(value,q,inverse*1048576.0f,20);
        bits -= 20;
    }
    if (bits) value = quartet_tf::advance(value,q,inverse*float(1u<<bits),bits);
    return quartet_tf::canonical(value,q);
}

// At a prime divisor of Phi_10(B^m), B^(5m)=-1. Test the polynomial
// separately on every hit, since this power also detects B^m=-1.
__device__ __forceinline__ uint64_t phi_power(uint64_t k, uint64_t odd, uint32_t shift) {
    using quartet_tf::W;
    const W u = (5*k)<<21;
    const W q = u+1;
    // u^3 = k*2^63 mod R. The cubic term matters for odd k.
    const W inverse = 1-u+u*u-(k<<63);
    W x = phi_seed(q,odd,shift);
    #pragma unroll
    for (int i=0; i<20; ++i) x = phi_product(x,x,inverse,q);
    const W x2 = phi_product(x,x,inverse,q);
    const W x4 = phi_product(x2,x2,inverse,q);
    const W x5 = phi_product(x4,x,inverse,q);
    return x5 >= q ? x5-q : x5;
}

__device__ __forceinline__ uint64_t phi_minus_one(uint64_t k) {
    using quartet_tf::W;
    const W q = ((5*k)<<21)+1;
    const float inverse = __frcp_rn(__ll2float_rn(quartet_tf::I(q)));
    // R/q < 2^20, so the estimate rounds to within one of R/q.
    const int multiple = __float2int_rn(inverse*0x1p64f);
    return quartet_tf::canonical(W(multiple)*q,q);
}
