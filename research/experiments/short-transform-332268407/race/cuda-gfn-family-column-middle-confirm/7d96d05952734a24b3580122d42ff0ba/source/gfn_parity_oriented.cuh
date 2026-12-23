#pragma once
#include <stdint.h>

#if defined(__CUDACC__) || defined(__CUDA__)
#define ORIENTED_INLINE __host__ __device__ __forceinline__
#else
#define ORIENTED_INLINE inline
#endif

namespace parity_oriented {
using U = uint32_t;
using S = int32_t;
using I = int64_t;
using W = uint64_t;
constexpr U n = 1u << 21;
constexpr U primes[] = {1085276161, 1083703297, 1006108673, 976224257, 957349889, 1103626241, 1102053377, 1099431937, 1095761921, 1092616193, 1091043329};
static_assert(7*W(primes[0]) < 2*(W(1)<<32));

struct alignas(8) Root {
    S value, quotient;
};

inline Root encode(U w, U q) {
    const S t = w>q/2 ? S(w)-S(q) : S(w);
    const S magnitude = S(((W(t<0 ? -t : t)<<32)+q/2)/q);
    return {t,t<0 ? -magnitude : magnitude};
}

// Round to nearest, breaking exact half ties upward.
ORIENTED_INLINE S rounded_high(S x, S y) {
    return S((I(x)*y+(I(1)<<31))>>32);
}

ORIENTED_INLINE S high(S a, S b) {
#if defined(__CUDA_ARCH__)
    return __mulhi(a,b);
#else
    return S((I(a)*b)>>32);
#endif
}

ORIENTED_INLINE S times(S x, Root root, S q) {
    const S quotient = rounded_high(x,root.quotient);
    return S(U(x)*U(root.value)-U(quotient)*U(q));
}

ORIENTED_INLINE S finish(I total, S q) {
    const S correction = S(U(total)*(2u-U(q)));
    return S(total>>32)-high(correction,q);
}

ORIENTED_INLINE S reduce(S x, S q) {
    return x+(x<0 ? q : -q);
}

ORIENTED_INLINE S center(S x, S q) {
    if (x>q/2) x -= q;
    if (x<-q/2) x += q;
    return x;
}

// Reverse the node below a swapped inverse branch. Its twiddle uses
// the mirror value -1/w. The two children acquire opposite square scales.
template<bool Reverse>
ORIENTED_INLINE void forward(S& a, S& b, Root root, S q) {
    const S x = reduce(Reverse ? b : a,q);
    const S y = times(Reverse ? a : b,root,q);
    a = Reverse ? x-y : x+y;
    b = Reverse ? -x-y : x-y;
}

// One input came from a reduced sum, the other from a compact product.
// Ordinary nodes use the mirror -1/w. Swapped nodes use w directly.
template<bool Swap, bool EvenPair=false>
ORIENTED_INLINE void inverse(S& a, S& b, Root root, S q) {
    const U raw = U(a)+U(b);
    const U threshold = EvenPair ? 2u*U(q) : 0x7fffffffu;
    const S sum = S(raw+(raw>threshold ? U(q) : -U(q)));
    const S weighted = times(Swap ? a-b : b-a,root,q);
    a = Swap ? weighted : sum;
    b = Swap ? sum : weighted;
}

// Reverse computes Y^-1 times the two-term square. The paired children
// use Y=w and Y=-w respectively. Their root arguments are w or -1/w.
template<bool Reverse, bool Negative>
ORIENTED_INLINE void terminal(S& a, S& b, Root root, S q) {
    const S x = reduce(Reverse ? b : a,q);
    const S y = reduce(Reverse ? a : b,q);
    const S z = times(Reverse != Negative ? -y : y,root,q);
    const S even = finish(I(x)*x+I(y)*z,q);
    const S odd = finish(2*(I(x)*(Reverse ? z : y)),q);
    a = even;
    b = (Reverse || Negative) ? odd : center(odd,q);
}
} // namespace parity_oriented
#undef ORIENTED_INLINE
