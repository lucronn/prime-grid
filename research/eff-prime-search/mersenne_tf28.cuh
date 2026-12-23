#pragma once
#include <cuda_runtime.h>
#include <stdint.h>

// q=2pk+1 in [2^67,2^78), 2^28 <= p < 2^30-83. Return 2^-p mod q
// as a low 32-bit word and a high word. No primality assumption on q.
__device__ __forceinline__ ulonglong2 inverse_power28(uint32_t p, uint64_t k) {
    using U = uint32_t;
    using W = uint64_t;
    constexpr U bits = 28;
    constexpr U mask = (1u<<bits)-1;
    W lo = W(U(k))*(2*p)+1;
    W hi = (k>>32)*(2*p)+(lo>>32);
    U q0 = U(lo) & mask;
    U q1 = ((U(lo)>>28) | (U(hi)<<4)) & mask;
    U q2 = U(hi>>24);
    U inv = (3*q0)^2u;
    inv *= 2u-q0*inv;
    inv *= 2u-q0*inv;
    inv *= 2u-q0*inv;
    inv = 0u-inv;

    // R=2^84. For prefix u of p+83, x = R/2^(u+1) mod q.
    // The leading 6 bits give 32<=u<=63, so 2^(83-u) fits in two limbs.
    const U code = p+83;
    const int left = 26-__clz(code);
    W initial = W(1) << (83-(code>>left));
    U a = U(initial)&mask, b = U(initial>>bits), c = 0;
    for (int i=left-1; i>=0; --i) {
        // cancel three low limbs of x^2 using m*q. Since x<3q,
        // y=(x^2+m*q)/R < (1+9/64)q. Keep the bit from doubling in
        // each limb locally instead of propagating carries. Then a,b
        // are below 2^29, c<3*2^22 and each column fits in 61 bits.
        W s0 = W(a)*a;
        U m0 = (U(s0)*inv)&mask;
        W s1 = W(2*a)*b + W(m0)*q1 + ((s0 + W(m0)*q0)>>bits);
        U m1 = (U(s1)*inv)&mask;
        W s2 = W(2*a)*c + W(b)*b + W(m0)*q2 + W(m1)*q1
             + ((s1 + W(m1)*q0)>>bits);
        U m2 = (U(s2)*inv)&mask;
        W s3 = W(2*b)*c + W(m1)*q2 + W(m2)*q1 + ((s2 + W(m2)*q0)>>bits);
        W s4 = W(c)*c + W(m2)*q2 + (s3>>bits);
        U shift = 1u-((code>>i)&1u);
        a = (U(s3)&mask)<<shift;
        b = (U(s4)&mask)<<shift;
        c = U(s4>>bits)<<shift;
    }
    W lower = (W(b)<<bits)+a;
    W upper = (W(c)<<24)+(lower>>32);
    U bottom = U(lower);
    #pragma unroll
    for (int j=0; j<2; ++j) {
        if (upper>hi || (upper==hi && bottom>=U(lo))) {
            upper -= hi+(bottom<U(lo));
            bottom -= U(lo);
        }
    }
    return make_ulonglong2(bottom,upper);
}
