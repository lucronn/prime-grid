#pragma once

#include <stdint.h>

namespace gfn_deferred {
using U = uint32_t;

// Last two inverse levels of a Shoup column. Each input is below 2q.
// The first level still needs that bound on output. On the last level
// the CRT weights accept either lift, so even the sum can stay below 4q.
template<class Field>
__device__ __forceinline__ void final_pairs(U* x, Field f, const typename Field::Root* w) {
    #pragma unroll
    for (int i = 0; i < 4; ++i) {
        f.template apply<true>(x[i], x[i+4], w[3]);
        f.template apply<true>(x[i+8], x[i+12], w[2]);
    }
    #pragma unroll
    for (int i = 0; i < 8; ++i) {
        const U a = x[i], b = x[i+8];
        x[i] = a+b;
        x[i+8] = f.times(b+2*f.q-a, w[1]);
    }
}
} // namespace gfn_deferred
