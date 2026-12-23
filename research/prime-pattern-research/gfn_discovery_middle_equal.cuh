#pragma once
#include <stdint.h>

#if defined(__CUDA__) || defined(__CUDACC__)
#include <cuda_runtime.h>
#define MIDDLE_CHECK __device__ __forceinline__
#else
#define MIDDLE_CHECK inline
#endif

namespace middle_equal {
using U = uint32_t;
using S = int32_t;
using I = int64_t;

struct Basis {
    S q[11], scale[11], scaled_radix[11], inverse;
};

MIDDLE_CHECK I incoming(U c, U r) {
    constexpr Basis basis =
#include "middle_basis.inc"
    ;
    constexpr I q = basis.q[0];
    const I residue = ((I(S(r))-S(c))*basis.inverse)%q;
    if (residue > q/2) return residue-q;
    if (residue < -q/2) return residue+q;
    return residue;
}

// For delta = Jk - Bk, the first field directly determines Jk.
// Compare logical arms, independently of the rotating device allocations.
MIDDLE_CHECK U compare_digit(const U* c, const U* r, const U* d, const U* x, int i, int n) {
    constexpr Basis basis =
#include "middle_basis.inc"
    ;
    const I prior = incoming(c[i],r[i]);
    const I outgoing = i+1 == n ? -incoming(c[0],r[0]) : incoming(c[i+1],r[i+1]);
    const bool valid = -2 <= prior && prior <= 2 && -2 <= outgoing && outgoing <= 2;
    U mask = U(!valid);
    #pragma unroll
    for (int j=0; j<11; ++j) {
        const int slot = j*n+i;
        const I a = S(c[slot]), b = S(r[slot]);
        const I q = basis.q[j];
        const I cap = (j<5 ? 17 : 16)*q;
        if (16*a <= -cap || 16*a >= cap || 16*b <= -cap || 16*b >= cap) mask |= 1;
        const I expected = prior*basis.scale[j]-outgoing*basis.scaled_radix[j];
        if ((b-a-expected)%q) mask |= 1;
        if (c[slot] != d[slot]) mask |= 2;
        if (r[slot] != x[slot]) mask |= 4;
    }
    return mask;
}
} // namespace middle_equal
#undef MIDDLE_CHECK
