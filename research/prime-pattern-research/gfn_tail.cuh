#pragma once

#include <stdint.h>

#if defined(__CUDACC__) || defined(__CUDA__)
#define TAIL_INLINE __host__ __device__ __forceinline__
#else
#define TAIL_INLINE inline
#endif

namespace gfn_tail {
using U = uint32_t;
using W = uint64_t;

TAIL_INLINE U high(U a, U b) {
#if defined(__CUDA_ARCH__)
    return __umulhi(a,b);
#else
    return U((W(a)*b) >> 32);
#endif
}

TAIL_INLINE U reduce(U value, U bound) {
    return value < bound ? value : value-bound;
}

// Negate the argument before Shoup multiplication. Since x<=2q<2^31,
// the returned representative lies in [0,1.5q) for either sign.
TAIL_INLINE U weight(U x, U q, U root, U quotient, bool negative) {
    const U input = negative ? 2*q-x : x;
    return input*root-high(input,quotient)*q;
}

// All totals are below 8q^2 < 2q*2^32. The high word is below 2q.
template<int Degree>
TAIL_INLINE U finish(W sum, U q) {
    const U m = U(sum)*(2u-q);
    const U value = reduce(U(sum >> 32)+q-high(m,q),2*q);
    // Restore the inverse doubling skipped in the four-term square.
    if constexpr (Degree == 4) return 2*reduce(value,q);
    return value;
}

// Square a polynomial modulo X^Degree - (+/-root). Match the scale
// of the original two-term fold followed by any skipped inverse level.
template<int Degree>
TAIL_INLINE void square(U* x, U q, U root, U quotient, bool negative) {
    static_assert(Degree == 2 || Degree == 4);
    U a = reduce(x[0],2*q);
    U b = reduce(x[1],2*q);
    if constexpr (Degree == 2) {
        const U tb = weight(b,q,root,quotient,negative);
        x[0] = finish<2>(W(a)*a+W(b)*tb,q);
        x[1] = finish<2>(W(a+a)*b,q);
    } else {
        // With a,b canonical, the four sums are below (7,8,8,8)*q^2.
        a = reduce(a,q);
        b = reduce(b,q);
        const U c = reduce(x[2],2*q);
        const U d = reduce(x[3],2*q);
        const U tc = weight(c,q,root,quotient,negative);
        const U td = weight(d,q,root,quotient,negative);
        x[0] = finish<4>(W(a)*a+W(c)*tc+W(b+b)*td,q);
        x[1] = finish<4>(W(a+a)*b+W(c+c)*td,q);
        x[2] = finish<4>(W(b)*b+W(a+a)*c+W(d)*td,q);
        x[3] = finish<4>(W(a+a)*d+W(b+b)*c,q);
    }
}
} // namespace gfn_tail

#undef TAIL_INLINE
