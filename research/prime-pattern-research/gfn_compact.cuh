#pragma once

#include <stdexcept>
#include "gfn_tail.cuh"

#ifdef __CUDACC__
#define COMPACT_INLINE __device__ __forceinline__
#else
#define COMPACT_INLINE inline
#endif

namespace compact {
using U = uint32_t;
using W = uint64_t;

// A nonzero twiddle w has a nonintegral quotient w*2^32/q. Its
// ceiling recovers w by high multiplication and its floor by k-1.
struct Field {
    using Root = U;
    U q;
    explicit COMPACT_INLINE Field(U modulus) : q(modulus) {}

    static U encode(U w, U p) {
        const U k = U((W(w)<<32)/p)+1;
        if (!w || w >= p || gfn_tail::high(k,p) != w)
            throw std::runtime_error("invalid compact root");
        return k;
    }

    COMPACT_INLINE U root(U k) const {
        return gfn_tail::high(k,q);
    }

    // For every unsigned x, this is in (-q,q) modulo 2^32.
    COMPACT_INLINE U multiply(U x, U k) const {
        return x*root(k)-gfn_tail::high(x,k)*q;
    }

    template<bool Inverse>
    COMPACT_INLINE void apply(U& a, U& b, U k) const {
        if constexpr (Inverse) {
            const U difference = b+2*q-a;
            a = gfn_tail::reduce(a+b,2*q);
            b = q+multiply(difference,k);
        } else {
            const U x = gfn_tail::reduce(a,2*q)+q;
            const U y = multiply(b,k);
            a = x+y;
            b = x-y;
        }
    }

    // The lazy carry's first multiplication reduces either lift to
    // the same canonical CRT weight. This buffer is internal to a step.
    COMPACT_INLINE U canonical(U x) const { return x; }
};
} // namespace compact

#undef COMPACT_INLINE
