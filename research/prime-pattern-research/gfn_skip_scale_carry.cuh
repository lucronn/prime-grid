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
    S weight[6];
    I cross;
};

struct Correction {
    S current, previous;
    I cross;
};

struct Plan {
    S q[fields], negative_radix[5];
    S ratio, rate;
    Row large_projection, small_projection;
    Row to_small[5], to_large[6];
    S small_output[5];
    Correction adjust[fields];
};

template<int A>
DITHER_STEP constexpr Plan parameters();

#include "gfn_dither_plan.h"

// First exchange carries k in the five smaller fields, plus its parity.
struct Residues {
    S p[5];
    U parity;
};

struct Lift {
    Residues current;
    S projection;
    S words[6];  // five raw square terms, overwritten by v and the lift
    W common;
    U parity;
};

DITHER_STEP S reduce(W bits, S q) {
    const S low = S(U(bits)*(2u-U(q)));
#if defined(__CUDA_ARCH__)
    const S correction = __mulhi(low,q);
#else
    const S correction = S((I(low)*q)>>32);
#endif
    return S(U(bits>>32)-U(correction));
}

// Unsigned intermediate sums also define the path taken after a damaged store.
template<bool Paired, int Count>
DITHER_STEP W dot(const S* x, const Row& row, W common) {
    W result = 0;
    if constexpr (Paired) {
        result -= common+W(row.cross);
        #pragma unroll
        for (int j=0; j+1<Count; j+=2) {
            const S first = S(U(x[j])+U(row.weight[j+1]));
            const S second = S(U(x[j+1])+U(row.weight[j]));
            result += W(I(first)*second);
        }
        if constexpr (Count%2) result += W(I(x[Count-1])*row.weight[Count-1]);
    } else {
        #pragma unroll
        for (int j=0; j<Count; ++j) result += W(I(x[j])*row.weight[j]);
    }
    return result;
}

template<bool Paired, int A>
DITHER_STEP void lift_at(const U* src, const uint8_t* parity,
                         U pitch, U offset, Lift& x, U index) {
    constexpr Plan plan = parameters<A>();
    x.parity = (index&1) ? 0 : parity[index/2]^parity[index/2+size/2];
    S u[6];
    U bit = 0;
    #pragma unroll
    for (int j=0; j<6; ++j) {
        u[j] = S(src[j*pitch+offset]);
        bit ^= U(u[j]);
    }
    x.current.parity = bit&1;
    W common = 0;
    if constexpr (Paired) {
        #pragma unroll
        for (int j=0; j<6; j+=2) common += W(I(u[j])*u[j+1]);
    }
    x.projection = S(I(dot<Paired,6>(u,plan.large_projection,common))>>33);
    #pragma unroll
    for (int j=0; j<5; ++j) {
        x.words[j] = S(src[(6+j)*pitch+offset]);
        x.current.p[j] = reduce(dot<Paired,6>(u,plan.to_small[j],common),plan.q[6+j]);
    }
}

template<bool Paired, int A>
DITHER_STEP S correction(Lift& x, const Residues& previous, U index, uint16_t draw) {
    constexpr Plan plan = parameters<A>();
    x.parity ^= previous.parity;
    U bit = x.parity;
    #pragma unroll
    for (int j=0; j<5; ++j) {
        const I incoming = index ? I(previous.p[j]) : -I(previous.p[j]);
        const I value = I(x.current.p[j])*plan.negative_radix[j]+incoming+x.words[j];
        x.words[j] = reduce(W(value),plan.q[6+j]);
        bit ^= U(x.words[j]);
    }
    x.common = 0;
    if constexpr (Paired) {
        x.common = W(I(x.words[0])*x.words[1])+W(I(x.words[2])*x.words[3]);
    }
    const S y = S(I(dot<Paired,5>(x.words,plan.small_projection,x.common))>>33);
    const I estimate = -I(x.projection)*plan.ratio-I(y)*(1<<22);
    const S lower = S(estimate>>49);
    const S lift = lower+S((U(lower)^bit)&1);
    x.words[5] = lift;
    if constexpr (Paired) x.common += W(I(x.words[4])*lift);
    // The unshifted sum can exceed 32 bits before truncation.
    const S small = S(U(y>>8)+(U(lift)<<19));
    return S((I(small)*plan.rate+(I(draw)<<40))>>56);
}

template<bool Paired, int A>
DITHER_STEP void emit_at(const Lift& x, S h, S previous, U* dst, uint8_t* next,
                         U pitch, U index, U offset) {
    constexpr Plan plan = parameters<A>();
    const S incoming = index ? previous : S(0u-U(previous));
    next[index] = uint8_t((x.parity^U(incoming))&1);
    const W cross = W(I(h)*incoming);
    #pragma unroll
    for (int j=0; j<fields; ++j) {
        W body = j<6 ? dot<Paired,6>(x.words,plan.to_large[j],x.common)
                     : W(I(x.words[j-6])*plan.small_output[j-6]);
        const Correction row = plan.adjust[j];
        if constexpr (Paired) {
            const S first = S(U(h)+U(row.previous));
            const S second = S(U(incoming)+U(row.current));
            body += W(I(first)*second)-cross-W(row.cross);
        } else {
            body += W(I(h)*row.current)+W(I(incoming)*row.previous);
        }
        dst[j*pitch+offset] = U(reduce(body,plan.q[j]));
    }
}

#if defined(__CUDACC__) || defined(__CUDA__)
// The T4 can place four 256-thread boundary blocks at up to 64 registers.
template<bool Paired, int A>
__global__ void __launch_bounds__(threads,4) carry(
        const U* __restrict__ src, const uint8_t* __restrict__ parity,
        const uint16_t* __restrict__ draws, U* __restrict__ dst, uint8_t* __restrict__ next) {
    __shared__ S words[5][threads], corrections[threads];
    __shared__ U bits[threads];
    const U lane = threadIdx.x;
    const U prev = lane ? lane-1 : 0;
    const U pos = blockIdx.x*payload+lane-2;
    const U i = pos&(size-1);
    Lift x;
    lift_at<Paired,A>(src,parity,size,i,x,i);
    #pragma unroll
    for (int j=0; j<5; ++j) words[j][lane] = x.current.p[j];
    bits[lane] = x.current.parity;
    __syncthreads();
    Residues prior;
    #pragma unroll
    for (int j=0; j<5; ++j) prior.p[j] = words[j][prev];
    prior.parity = bits[prev];
    const S h = correction<Paired,A>(x,prior,i,draws[i]);
    corrections[lane] = h;
    __syncthreads();
    if (lane<2 || pos>=size) return;
    emit_at<Paired,A>(x,h,corrections[prev],dst,next,size,i,i);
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
        throw std::invalid_argument("unsupported split multiplier");
}
#endif
} // namespace dither_carry
#undef DITHER_STEP
