#pragma once
#include <stdint.h>
#if defined(__CUDA__) || defined(__CUDACC__)
#include <cuda_runtime.h>
#define QUARTET_FN __host__ __device__ __forceinline__
#else
#define QUARTET_FN inline
#endif

namespace quartet {
using S = int32_t;
using U = uint32_t;
using Wide = int64_t;
struct alignas(8) Constant { S value, aux; };
struct Four { S a, b, c, d; };
struct Input { Four inverse, forward; };
struct Output { Four recovered, spectrum; };
struct Plan {
    S q;
    U reciprocal;
    Constant eta, unit, eta3, negative_unit;
};

enum Mode { Original, Separate, Shared, Compact };

QUARTET_FN S rounded(S x, S y) {
    return S((Wide(x)*y+(Wide(1)<<31))>>32);
}

QUARTET_FN S high(S x, S y) {
#if defined(__CUDA_ARCH__)
    S result;
    asm("mul.hi.s32 %0, %1, %2;" : "=r"(result) : "r"(x), "r"(y));
    return result;
#else
    return S((Wide(x)*y)>>32);
#endif
}

template<bool Montgomery>
QUARTET_FN Constant decode(S code, const Plan& field) {
    if constexpr (Montgomery) return {code, S(U(code)*field.reciprocal)};
    return {rounded(code,field.q),code};
}

template<bool Montgomery>
QUARTET_FN S times(S x, Constant c, S q) {
    if constexpr (Montgomery) {
        const S low = S(U(x)*U(c.aux));
        // Store q*v - 2^32*C, so a signed low-word tie rounds upward.
        return high(low,q)-high(x,c.value);
    }
    return S(U(x)*U(c.value)-U(rounded(x,c.aux))*U(q));
}

QUARTET_FN S center(S x, S q) {
    if (x>q/2) x -= q;
    if (x<-q/2) x += q;
    return x;
}

QUARTET_FN S fold(S x, S q) {
    const S multiple = ((x>>29)+1)>>1;
    return S(U(x)-U(multiple)*U(q));
}

// Compare independent inverse and forward inputs. A shared row corresponds to
// inverse at -j-delta and the next forward at j, outside the sparse exceptions.
template<Mode mode, bool Montgomery, bool Large>
QUARTET_FN Output apply(Input x, const Plan& field, const Constant* inverse,
                        const Constant* forward, const S* compact) {
    const S q = field.q;
    Constant factor[4];
    #pragma unroll
    for (int i=0; i<4; ++i) {
        if constexpr (mode==Compact) factor[i] = decode<Montgomery>(compact[i],field);
        else factor[i] = inverse[i];
    }
    const auto y = x.inverse;
    S a = y.a+y.b;
    if constexpr (mode==Original || Large) a = fold(a,q);
    const S b = y.a-y.b;
    const S c = y.c+y.d;
    const S d = times<Montgomery>(y.c-y.d,field.negative_unit,q);
    const Four returned{times<Montgomery>(a+c,factor[0],q),times<Montgomery>(b+d,factor[1],q),
                        times<Montgomery>(a-c,factor[2],q),times<Montgomery>(b-d,factor[3],q)};

    const auto z = x.forward;
    S even, odd, plus, minus;
    if constexpr (mode==Original) {
        const S i2 = times<Montgomery>(z.c,field.unit,q);
        const S i3 = times<Montgomery>(z.d,field.unit,q);
        even = fold(z.a+i2,q);
        odd = fold(z.a-i2,q);
        plus = times<Montgomery>(z.b+i3,field.eta,q);
        minus = times<Montgomery>(z.b-i3,field.eta3,q);
    } else {
        const Constant base = mode==Separate ? forward[0] : factor[2];
        const Constant rotated = mode==Separate ? forward[1] : factor[0];
        even = times<Montgomery>(z.a+z.c,base,q);
        odd = times<Montgomery>(z.a-z.c,base,q);
        plus = times<Montgomery>(z.b+z.d,base,q);
        minus = times<Montgomery>(z.b-z.d,rotated,q);
    }
    const Four spectrum{center(even+plus,q),center(even-plus,q),
                        center(odd+minus,q),center(odd-minus,q)};
    return {returned,spectrum};
}
} // namespace quartet
#undef QUARTET_FN
