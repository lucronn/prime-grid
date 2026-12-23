#pragma once
#include "gfn_progression.cuh"

// Opt-in Euler predicate for q = 1 + 2^24 t, 2^60 <= t < 2^61.
// Its 30-bit words are private. The main join still uses 29-bit words.
namespace four_gate90 {
using progression::U;
using progression::W;
using progression::Big;
constexpr U bits = 30, mask = (1u << bits)-1;
struct Limbs { U a, b, c; };

// Port the diagonal square from gfn_inverse_gate.cuh to B=2^30, R=B^3.
// The input is below 2q. The doubled square's largest column is <6B^2.
// Adding <=3 correction products and a carry <10B gives <9B^2+10B,
// still below 2^64. The next carry is therefore <10B by induction.
// Since (q-1)^2 is a multiple of B, q-2 equals -q^-1 modulo B.
// The lazy output is <q+8q^2/R < 5q/4 for this entire band.
__device__ __forceinline__ Limbs square(Limbs x, Limbs q, U bit) {
    const W a = x.a, b = x.b, c = x.c;
    const U inverse = q.a-2u;
    const W low = (a*a) << bit;
    const U m0 = (U(low)*inverse)&mask;
    const W first = ((a*b) << (bit+1))+W(m0)*q.b+((low+W(m0)*q.a) >> bits);
    const U m1 = (U(first)*inverse)&mask;
    const W second = ((b*b+2*a*c) << bit)+W(m0)*q.c+W(m1)*q.b
                     +((first+W(m1)*q.a) >> bits);
    const U m2 = (U(second)*inverse)&mask;
    const W third = ((b*c) << (bit+1))+W(m1)*q.c+W(m2)*q.b
                    +((second+W(m2)*q.a) >> bits);
    const W top = ((c*c) << bit)+W(m2)*q.c+(third >> bits);
    return {U(third)&mask, U(top)&mask, U(top >> bits)};
}

__device__ __forceinline__ Limbs inverse_power(W t) {
    const Limbs q{1u+((U(t)<<24)&mask), U(t>>6)&mask, U(t>>36)};
    // -t = -prefix * 2^55 + (suffix mod 2^55).
    // 32 <= prefix <= 64, so 2^(90-prefix) fits in the first two words.
    const U prefix = 1+U((t-1)>>55);
    const W initial = W(1) << (90-prefix);
    Limbs x{U(initial)&mask, U(initial>>bits), 0};
    const W suffix = W(0)-t;
    #pragma unroll 1
    for (int i=54; i>=0; --i) x = square(x,q,U(suffix>>i)&1);
    #pragma unroll 1
    for (int i=0; i<23; ++i) x = square(x,q,0);
    return x;
}

// For z < 2q, z represents one iff z+u*q=R for an integer 0<u<64.
// Then q == 1 mod 2^24 fixes u from z's low word. Keep the final sum
// wide since the product can exceed 2^90. The bound is <2^92.
__device__ __forceinline__ bool is_one(W t, Limbs x) {
    const U u = (0u-x.a)&0xffffffu;
    const Big z = (Big(x.c)<<60) | (W(x.b)<<30) | x.a;
    return u<64 && z+u*((Big(t)<<24)+1) == (Big(1)<<90);
}

__device__ __forceinline__ bool passes(W t) {
    // q is odd, so 2^(-t*2^23) equals 1 iff 2^((q-1)/2) does.
    return is_one(t,inverse_power(t));
}
} // namespace four_gate90
