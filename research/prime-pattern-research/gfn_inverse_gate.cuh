#pragma once
#include "gfn_progression.cuh"

#if defined(__CUDACC__) || defined(__CUDA__)
#define GATE_INLINE __host__ __device__ __forceinline__
#else
#define GATE_INLINE inline
#endif

namespace progression::inverse_gate {

struct Row {
    U prime, reciprocal, packed, stride;
};

// packed holds the split origin in bits 0..12 and the inverse wheel stride above.
GATE_INLINE U first_strike(Row row, W first) {
    const U p = row.prime;
    const U low = Position::reduce(U(first),p,row.reciprocal);
    const U high = Position::reduce(U(first >> 32),p,row.reciprocal);
    const U radix = 0u-row.reciprocal*p;
    const U residue = Position::reduce(low+high*radix,p,row.reciprocal);
    const U base = Position::reduce(residue*(row.packed >> 13),p,row.reciprocal);
    const U split = row.packed&8191;
    const U origin = Position::reduce(split,p,row.reciprocal);
    return split+(base > origin ? p : 0)-base;
}

GATE_INLINE U available(U length, U word) {
    const U start = 32*word;
    if (length <= start) return 0;
    if (length >= start+32) return UINT32_MAX;
    return (1u << (length-start))-1;
}

// Given x < 2q and q < 2^84, REDC(2^bit x^2) < 2q with no final subtraction.
// All five columns and their carries fit in 64 bits even for bit=1.
GATE_INLINE Digits square(Digits x, Digits q, U bit) {
    const W a = x.a, b = x.b, c = x.c;
    const U inverse = q.a-2;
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
    Digits z;
    z.a = U(third)&mask;
    z.b = U(top)&mask;
    z.c = U(top >> bits);
    return z;
}

GATE_INLINE U width(W k) {
#ifdef __CUDA_ARCH__
    return 64-__clzll(k);
#else
    return 64-__builtin_clzll(k);
#endif
}

// This specialization is for 2^48 <= k < 2^60, the 73 through 84-bit bands.
GATE_INLINE Digits inverse_power(W k) {
    const Digits q((Big(k) << 24)+1);
    const U length = width(k)-6;
    const U prefix = 1+U((k-1) >> length);
    Digits x(W(1) << (87-prefix));
    const W suffix = W(0)-k;
    #pragma unroll 1
    for (int i=int(length)-1; i>=0; --i)
        x = square(x,q,U(suffix >> i)&1);
    #pragma unroll 1
    for (int i=0; i<23; ++i) x = square(x,q,0);
    return x;
}

// Test z + t(1 + 2^24 k) = 2^87. Bounding t before multiplication prevents wrap.
GATE_INLINE bool is_one(W k, Digits z) {
    const U t = (0u-z.a)&0xffffffu;
    const W high = (W(z.c) << 34)+(W(z.b) << 5)+((z.a+t) >> 24);
    return t < (1u << (64-width(k))) && W(t)*k == (W(1) << 63)-high;
}

GATE_INLINE bool passes(W k) {
    return is_one(k,inverse_power(k));
}

} // namespace progression::inverse_gate
#undef GATE_INLINE
