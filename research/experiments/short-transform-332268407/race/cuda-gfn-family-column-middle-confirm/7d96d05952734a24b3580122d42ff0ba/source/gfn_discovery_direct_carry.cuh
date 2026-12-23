#pragma once
#include <stdint.h>
#if defined(__CUDA__) || defined(__CUDACC__)
#include <cuda_runtime.h>
#define DIRECT_STEP __host__ __device__ __forceinline__
#else
#define DIRECT_STEP inline
#endif

namespace direct {
using U = uint32_t;
using S = int32_t;
using W = uint64_t;
using I = int64_t;

struct Row {
    S weight[8];
    I cross;
};

struct Plan {
    S q[11], input[11];
    U folded[11];
    bool scaled, correct[6];
    S radix[6];
    Row first[6], hi, lo;
    S recip, whole, frac;
    Row output[11];
};

template<int A>
DIRECT_STEP constexpr Plan parameters();
#include <gfn_discovery_direct_plan.h>

struct First {
    S p[6], sent[6];
};

struct Projection {
    S terms[8];  // Six raw words, lift, preceding h.
    W common;
    S h;
};

DIRECT_STEP S high(S x, S y) {
#if defined(__CUDA_ARCH__)
    return __mulhi(x,y);
#else
    return S((I(x)*y)>>32);
#endif
}

DIRECT_STEP S reduce(W x, S q) {
    const S low = S(U(x)*(2u-U(q)));
    return S(U(x>>32)-U(high(low,q)));
}

// Unsigned accumulation allows partial sums to wrap. The signed final
// numerators and the two inputs to every product satisfy the row bounds.
template<int Count>
DIRECT_STEP W paired(const S* words, const Row& row, W common) {
    W total = W(0)-common-W(row.cross);
    #pragma unroll
    for (int i=0; i+1<Count; i+=2) {
        const S left = S(U(words[i])+U(row.weight[i+1]));
        const S right = S(U(words[i+1])+U(row.weight[i]));
        total += W(I(left)*right);
    }
    if constexpr (Count%2) total += W(I(words[Count-1])*row.weight[Count-1]);
    return total;
}

template<int A>
DIRECT_STEP First recover(const U* input, int stride, const uint8_t* parity, U index) {
    constexpr Plan plan = parameters<A>();
    S x[11];
    #pragma unroll
    for (int j=0; j<11; ++j) {
        const U src = input[j*stride];
        if constexpr (plan.scaled) x[j] = S(src);
        else x[j] = S(U(high(S(src),plan.input[j]))-U(high(S(src*plan.folded[j]),plan.q[j])));
    }
    First result;
    const W common = W(I(x[0])*x[1])+W(I(x[2])*x[3]);
    #pragma unroll
    for (int j=0; j<6; ++j) {
        result.p[j] = reduce(paired<5>(x,plan.first[j],common),plan.q[5+j]);
        result.sent[j] = S(U(x[5+j])-U(result.p[j]));
    }

    // Off-diagonal terms cancel modulo two, including the negated wrap.
    const U diagonal = (index&1) ? 0u : U(parity[index/2]^parity[index/2+(1u<<20)]);
    const U beta = diagonal^U(x[0]^x[1]^x[2]^x[3]^x[4]);
    const S w = result.sent[0];
    const U sign = U(w>>31);
    const U mismatch = 0u-((beta^U(w))&1u);
    result.sent[0] = S(U(w)-(((U(plan.q[5])^sign)-sign)&mismatch));
    return result;
}

template<int A>
DIRECT_STEP Projection project(const First& x, const S* previous, U draw) {
    constexpr Plan plan = parameters<A>();
    Projection result;
    S* v = result.terms;
    #pragma unroll
    for (int j=0; j<6; ++j) {
        const W numerator = W(I(x.p[j])*plan.radix[j])+W(previous[j]);
        const S q = plan.q[5+j];
        S word = reduce(numerator,q);
        if (plan.correct[j]) {
            if (word>q/2) word -= q;
            if (word<-q/2) word += q;
        }
        v[j] = word;
    }
    result.common = W(I(v[0])*v[1])+W(I(v[2])*v[3])+W(I(v[4])*v[5]);
    const W top = paired<6>(v,plan.hi,result.common);
    const W low = paired<6>(v,plan.lo,result.common);
    const I scaled = I(S(I(top)>>24))*plan.recip;
    
    const S z = S(scaled>>48);
    const S flip = (z^previous[0]^v[0]^v[1]^v[2]^v[3]^v[4]^v[5])&1;
    const S level = -z-flip;
    // The low contribution can exceed a signed word after the shift.
    const I extra = I(low+(W(draw)<<32))>>24;
    const W remainder = top+W(extra)+W(I(level)*plan.frac);
    result.h = S(U(level)*U(plan.whole)+U(I(remainder)>>24));
    v[6] = level;
    v[7] = previous[0]&1;
    return result;
}

template<int A>
DIRECT_STEP uint8_t emit(Projection& x, S previous, U* output, int stride) {
    constexpr Plan plan = parameters<A>();

    const uint8_t bit = uint8_t((x.terms[7]^previous)&1);
    x.terms[7] = previous;
    const W common = x.common+W(I(x.terms[6])*previous);
    #pragma unroll
    for (int i=0; i<5; ++i) {
        output[i*stride] = U(reduce(paired<8>(x.terms,plan.output[i],common),plan.q[i]));
    }
    const S correction[2] = {x.h,previous};
    const W cross = W(I(x.h)*previous);
    #pragma unroll
    for (int i=5; i<11; ++i) {
        const Row& row = plan.output[i];
        const W value = paired<2>(correction,row,cross)+W(I(x.terms[i-5])*row.weight[2]);
        output[i*stride] = U(reduce(value,plan.q[i]));
    }
    return bit;
}
} // namespace direct
#undef DIRECT_STEP
