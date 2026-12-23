#pragma once

#include <stdint.h>
#include <stdexcept>
#if defined(__CUDACC__) || defined(__CUDA__)
#include <cuda_runtime.h>
#define DITHER_STEP __host__ __device__ __forceinline__
#else
#define DITHER_STEP inline
#endif

namespace dither_carry {
using U = uint32_t;
using S = int32_t;
using I = int64_t;
using W = uint64_t;
constexpr U size = 1u << 21;
constexpr int fields = 11;
constexpr int threads = 256;
constexpr int payload = threads-2;

struct Row {
    S a[12];
    I cross;
};

struct Plan {
    S q[fields];
    S weights[fields];
    U folded[fields];
    S raw[fields];
    S cancel[fields];
    bool recenter[fields];
    S parity[12];
    S reciprocal;
    I high_slope;
    Row slope_hi, slope_lo, frac_hi, frac_lo, matrix[fields];
};

template<int Multiplier>
DITHER_STEP constexpr Plan parameters();

#include "gfn_dither_plan.h"

struct Slope {
    I hi, lo;
};

struct Lift {
    S t[12];
    I common;
    U diagonal;
};

struct Quotient {
    S z[fields];
    U parity;
};

DITHER_STEP S high(S x, S y) {
#if defined(__CUDA_ARCH__)
    return __mulhi(x,y);
#else
    return S((I(x)*y)>>32);
#endif
}

// src contains c*(n/2)/R^5. Precombine the two low-word factors.
// Its canonical range and centered weight bound the result by 3q/4.
DITHER_STEP S recover(U x, S weight, U folded, S q) {
    S t = high(S(x),weight)-high(S(x*folded),q);
    if (t>q/2) t -= q;
    if (t<-q/2) t += q;
    return t;
}

template<bool Paired, int Count=12>
DITHER_STEP I dot(const S* x, const Row& row, I common) {
    if constexpr (Paired) {
        W value = W(0)-W(common)-W(row.cross);
        #pragma unroll
        for (int k=0; k<Count; k+=2) {
            const S u = x[k]+row.a[k+1];
            const S v = x[k+1]+row.a[k];
            value += W(I(u)*v);
        }
        return I(value);
    } else {
        I value = 0;
        #pragma unroll
        for (int k=0; k<Count; ++k) value += I(x[k])*row.a[k];
        return value;
    }
}

template<bool Paired, int Multiplier>
DITHER_STEP Slope lift(const U* src, const uint8_t* parity, U n, U i, Lift& x) {
    constexpr Plan p = parameters<Multiplier>();
    x.diagonal = (i&1) ? 0 : parity[i/2]^parity[i/2+n/2];
    U odd = x.diagonal;
    #pragma unroll
    for (int j=0; j<fields; ++j) {
        x.t[j] = recover(src[j*n+i],p.weights[j],p.folded[j],p.q[j]);
        odd ^= U(x.t[j]);
    }
    odd &= 1;
    x.common = 0;
    if constexpr (Paired) {
        #pragma unroll
        for (int k=0; k<10; k+=2) x.common += I(x.t[k])*x.t[k+1];
    }
    const I top = dot<Paired,10>(x.t,p.slope_hi,x.common)+I(x.t[10])*p.slope_hi.a[10];
    const S estimate = high(S(top>>24),p.reciprocal);
    x.t[11] = -(((estimate+1-S(odd)) & ~1)+S(odd));
    if constexpr (Paired) x.common += I(x.t[10])*x.t[11];
    return {top+x.t[11]*p.high_slope,dot<Paired>(x.t,p.slope_lo,x.common)};
}

// A row-specific interval calculation allows a signed lazy representative.
// For other grids the two widest fields may need a centering correction.
DITHER_STEP S montgomery(I value, S q, bool recenter) {
    const S correction = high(S(U(value)*(2u-U(q))),q);
    if (!recenter) return S(value>>32)-correction;
    I z = (value>>32)-correction;
    if (z>q/2) z -= q;
    if (z<-q/2) z += q;
    return S(z);
}

template<bool Paired, int Multiplier>
DITHER_STEP Quotient quotient(const Lift& x, Slope prev, U i, uint16_t draw) {
    constexpr Plan p = parameters<Multiplier>();
    const I high_part = dot<Paired>(x.t,p.frac_hi,x.common)
                      + (i ? prev.hi : -prev.hi)+(I(draw)<<14);
    const I low_part = dot<Paired>(x.t,p.frac_lo,x.common)+(i ? prev.lo : -prev.lo);
    const I small = (high_part+(low_part>>24))>>30;
    U bit = U(small);
    #pragma unroll
    for (int j=0; j<12; ++j) bit ^= U(x.t[j])&p.parity[j];
    Quotient result;
    result.parity = bit&1;
    #pragma unroll
    for (int j=0; j<fields; ++j) {
        const I value = dot<Paired>(x.t,p.matrix[j],x.common)+small;
        result.z[j] = montgomery(value,p.q[j],p.recenter[j]);
    }
    return result;
}

template<int Multiplier>
DITHER_STEP void emit(const Lift& x, const Quotient& current, const Quotient& prev,
                      U* dst, uint8_t* next, U n, U i) {
    constexpr Plan p = parameters<Multiplier>();
    next[i] = uint8_t(x.diagonal^prev.parity);
    #pragma unroll
    for (int j=0; j<fields; ++j) {
        const I value = I(x.t[j])*p.raw[j]+I(current.z[j])*p.cancel[j]
                      + (i ? prev.z[j] : -prev.z[j]);
        const S word = montgomery(value,p.q[j],false);
        dst[j*n+i] = U(word<0 ? word+p.q[j] : word);
    }
}

#if defined(__CUDACC__) || defined(__CUDA__)
template<bool Paired, int Multiplier>
__global__ void __launch_bounds__(threads,2) carry(
        const U* __restrict__ src, const uint8_t* __restrict__ parity,
        const uint16_t* __restrict__ draws, U* __restrict__ dst, uint8_t* __restrict__ next) {
    __shared__ I hi[threads], lo[threads];
    __shared__ S words[fields][threads];
    __shared__ U bits[threads];
    const U lane = threadIdx.x;
    const U previous = lane ? lane-1 : 0;
    const U pos = blockIdx.x*payload+lane-2;
    const U i = pos&(size-1);
    Lift x;
    const Slope slope = lift<Paired,Multiplier>(src,parity,size,i,x);
    hi[lane] = slope.hi;
    lo[lane] = slope.lo;
    __syncthreads();
    const Quotient z = quotient<Paired,Multiplier>(x,{hi[previous],lo[previous]},i,draws[i]);
    #pragma unroll
    for (int j=0; j<fields; ++j) words[j][lane] = z.z[j];
    bits[lane] = z.parity;
    __syncthreads();
    if (lane<2 || pos>=size) return;
    Quotient prev;
    #pragma unroll
    for (int j=0; j<fields; ++j) prev.z[j] = words[j][previous];
    prev.parity = bits[previous];
    emit<Multiplier>(x,z,prev,dst,next,size,i);
}

template<bool Paired>
inline void launch(const U* src, const uint8_t* parity, const uint16_t* draws,
                   U* dst, uint8_t* next, U multiplier) {
    constexpr U blocks = (size+payload-1)/payload;
    if (multiplier == 1)
        carry<Paired,1><<<blocks,threads>>>(src,parity,draws,dst,next);
    else if (multiplier == 3)
        carry<Paired,3><<<blocks,threads>>>(src,parity,draws,dst,next);
    else
        throw std::invalid_argument("unsupported dither multiplier");
}
#endif
} // namespace dither_carry
#undef DITHER_STEP
