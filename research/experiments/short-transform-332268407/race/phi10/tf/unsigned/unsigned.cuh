#pragma once
#include <cuda_runtime.h>
#include <stdint.h>

// Let R=2^64, R/4 < q < R. Give each input one 41-bit left shift
// modulo q. Since x<q, the exact quotient is below 2^41. The estimated
// quotient has absolute error <0.002 before flooring, so a single
// correction suffices. Keep the signed high word until that correction.
__device__ __forceinline__ uint64_t shift41(uint64_t x, uint64_t q, double scale) {
    const uint64_t multiple = __double2ull_rd(__ull2double_rn(x)*scale);
    const uint64_t low = x<<41;
    const uint64_t product = multiple*q;
    const uint64_t high = (x>>23)-__umul64hi(multiple,q)-(low<product);
    const uint64_t remainder = low-product;
    if (high==UINT64_MAX) return remainder+q;
    return high || remainder>=q ? remainder-q : remainder;
}

// m*q and a*b have the same low word. Their high-word difference lies
// strictly between -q and q, even when the top bit of q is set.
__device__ __forceinline__ uint64_t mont64(uint64_t a, uint64_t b,
                                          uint64_t inverse, uint64_t q) {
    const uint64_t m = a*b*inverse;
    const uint64_t upper = __umul64hi(a,b);
    const uint64_t correction = __umul64hi(m,q);
    return upper-correction+(upper<correction ? q : 0);
}

// Require shift>=18 and 0 < odd*2^(shift-18) < q. Two shifts then
// produce odd*2^shift*R. The candidate itself has 80 bits.
__device__ __forceinline__ uint64_t phi64_power(uint64_t k, uint64_t odd, uint32_t shift) {
    const uint64_t u = (5*k)<<21;
    const uint64_t q = u+1;
    const uint64_t inverse = 1-u+u*u-(k<<63);
    const double scale = 0x1p41/__ull2double_rn(q);
    uint64_t x = odd<<(shift-18);
    x = shift41(x,q,scale);
    x = shift41(x,q,scale);
    #pragma unroll
    for (int i=0; i<20; ++i) x = mont64(x,x,inverse,q);
    const uint64_t x2 = mont64(x,x,inverse,q);
    const uint64_t x4 = mont64(x2,x2,inverse,q);
    return mont64(x4,x,inverse,q);
}

__device__ __forceinline__ uint64_t phi64_minus_one(uint64_t k) {
    const uint64_t q = ((5*k)<<21)+1;
    uint64_t unit = 0-q;
    if (unit>=q) unit-=q;
    if (unit>=q) unit-=q;
    return q-unit;
}
