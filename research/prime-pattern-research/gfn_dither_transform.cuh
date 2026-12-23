#pragma once

#if defined(__CUDACC__) || defined(__CUDA__)
#include <cuda_runtime.h>
#define DITHER_INLINE __device__ __forceinline__
#else
#define DITHER_INLINE inline
#endif

#include <cstdint>
#include <stdexcept>
#include <vector>

namespace dither_transform {
#if !defined(__CUDACC__) && !defined(__CUDA__)
struct uint2 { uint32_t x, y; };
#endif

using U = uint32_t;
using W = uint64_t;
constexpr int size = 1 << 21;
constexpr int length = size/2;
constexpr int fields = 11;
constexpr int words = fields*size;
constexpr U primes[fields] = {
    2130706433, 2113929217, 1012924417, 1004535809, 998244353, 985661441,
    975175681, 962592769, 950009857, 943718401, 935329793
};

namespace detail {
inline U power(W x, U exponent, U q) {
    W value = 1;
    while (exponent) {
        if (exponent & 1) value = value*x % q;
        x = x*x % q;
        exponent >>= 1;
    }
    return U(value);
}

inline U primitive(U q) {
    for (U a=2; a<q; ++a) {
        const U root = power(a,(q-1)/size,q);
        if (power(root,length,q) == q-1) return root;
    }
    throw std::invalid_argument("missing dither transform root");
}
} // namespace detail

// Index zero records q. The other entries are the bit-reversed powers of
// a primitive n-th root with floor(2^32*w/q) for Shoup multiplication.
// Transpose the subtrees used by the middle kernel for adjacent lane reads.
inline std::vector<uint2> roots() {
    std::vector<uint2> table(fields*length);
    std::vector<U> powers(length);
    for (int field=0; field<fields; ++field) {
        const U q = primes[field];
        const U root = detail::primitive(q);
        uint2* out = table.data()+field*length;
        out[0] = {q,0};
        powers[0] = 1;
        int base = 1;
        for (int span=1; span<length; span*=2) {
            const W factor = detail::power(root,length/(2*span),q);
            for (int i=0; i<span; ++i) powers[span+i] = U(factor*powers[i] % q);
            // Column roots are unpermuted. Each middle subtree spans at most four levels.
            if (span<=512 || span==16*base) base = span;
            const int width = span/base;
            for (int group=0; group<width; ++group) {
                for (int i=0; i<base; ++i) {
                    const U w = powers[span+i*width+group];
                    out[span+group*base+i] = {w,U((W(w)<<32)/q)};
                }
            }
        }
    }
    return table;
}

namespace detail {
DITHER_INLINE U high(U x, U y) {
#if defined(__CUDA_ARCH__)
    return __umulhi(x,y);
#else
    return U((W(x)*y)>>32);
#endif
}

DITHER_INLINE U reduce(U x, U bound) {
    const U difference = x-bound;
    return x < difference ? x : difference;
}

// For any 32-bit x the truncated quotient underestimates by less than one
// before flooring. The result is below 2q, even on the two 31-bit fields.
DITHER_INLINE U times(U x, uint2 w, U q) {
    return x*w.x-high(x,w.y)*q;
}

// Forward ranges are [0,4q) on narrow fields and [0,2q) on wide ones.
// Inverse ranges are [0,2q) on both. Mirrored roots multiply to -1.
template<bool Wide, bool Inverse>
DITHER_INLINE void butterfly(U& a, U& b, uint2 w, U q) {
    const U bound = Wide ? q : 2*q;
    if constexpr (Inverse) {
        const U x = Wide ? reduce(a,q) : a;
        const U y = Wide ? reduce(b,q) : b;
        a = Wide ? x+y : reduce(x+y,2*q);
        b = times(y+bound-x,w,q);
    } else {
        const U x = reduce(a,bound);
        const U product = times(b,w,q);
        const U y = Wide ? reduce(product,q) : product;
        a = x+y;
        b = x+bound-y;
    }
}

template<bool Wide, bool Inverse, int Levels, int Base>
DITHER_INLINE void run(U* x, U q, const uint2* w, int start) {
    #pragma unroll
    for (int pass=0; pass<Levels; ++pass) {
        const int depth = Inverse ? Levels-1-pass : pass;
        const int half = 8 >> depth;
        #pragma unroll
        for (int group=0; group<(1<<depth); ++group) {
            const int first = Inverse ? 3*Base-1-start : start;
            const int sub = Inverse ? (1<<depth)-1-group : group;
            const int index = Base<512 ? (first<<depth)+sub
                                       : first+((1<<depth)-1+sub)*Base;
            const uint2 twiddle = w[index];
            #pragma unroll
            for (int i=0; i<half; ++i) {
                const int j = group*2*half+i;
                butterfly<Wide,Inverse>(x[j],x[j+half],twiddle,q);
            }
        }
    }
}

// q = 1 mod 2^21, so 2-q is the inverse modulo R=2^32. Narrow sums
// are below 8q^2 < 2qR. Wide sums are below 2q^2 < qR after reducing
// both operands and the weighted odd coefficient to [0,q).
template<bool Wide>
DITHER_INLINE U finish(W sum, U q) {
    const U m = U(sum)*(2u-q);
    const U value = U(sum>>32)+q-high(m,q);
    return Wide ? value : reduce(value,2*q);
}

template<bool Wide>
DITHER_INLINE void fold(U* x, U q, const uint2* w, int start) {
    const U bound = Wide ? q : 2*q;
    #pragma unroll
    for (int pair=0; pair<8; ++pair) {
        const U a = reduce(x[2*pair],bound);
        const U b = reduce(x[2*pair+1],bound);
        const uint2 parent = w[start+(3+pair/2)*131072];
        const U product = times(pair&1 ? bound-b : b,parent,q);
        const U weighted = Wide ? reduce(product,q) : product;
        x[2*pair] = finish<Wide>(W(a)*a+W(b)*weighted,q);
        x[2*pair+1] = finish<Wide>(W(a+a)*b,q);
    }
}

template<int Stride>
DITHER_INLINE int slot(int lane, int digit) {
    const int index = (16*(lane/Stride)+digit)*Stride+lane%Stride;
    return index ^ (index>>4);
}

DITHER_INLINE int paired_row(int block) {
    return (block>>1) ^ ((block&1) ? 511 : 0);
}

DITHER_INLINE int row_start(int physical) {
    return 512+(physical%32)*16+physical/32;
}

#if defined(__CUDACC__) || defined(__CUDA__)
template<int From, int To>
DITHER_INLINE void reorder(U* x, U* scratch, int lane) {
    __syncthreads();
    #pragma unroll
    for (int i=0; i<16; ++i) scratch[slot<From>(lane,i)] = x[i];
    __syncthreads();
    #pragma unroll
    for (int i=0; i<16; ++i) x[i] = scratch[slot<To>(lane,i)];
}

// Nine levels on groups of 16 adjacent columns of the 512 x 4096 image.
// Leave the rows permuted after the forward pass to save a transpose.
template<bool Wide, bool Inverse>
__global__ void __launch_bounds__(512,2) columns(U* dst, const U* src, const uint2* table) {
    __shared__ U scratch[8192];
    const int lane = threadIdx.x;
    const int field = blockIdx.y+(Wide ? 0 : 2);
    const int pos = field*size+blockIdx.x*16+(lane/16)*4096+lane%16;
    const uint2* w = table+field*length;
    const U q = w[0].x;
    U x[16];
    #pragma unroll
    for (int i=0; i<16; ++i) x[i] = src[pos+i*32*4096];
    if constexpr (!Inverse) {
        run<Wide,false,1,1>(x,q,w,1);
        reorder<512,256>(x,scratch,lane);
        run<Wide,false,4,2>(x,q,w,2+lane/256);
        reorder<256,16>(x,scratch,lane);
        run<Wide,false,4,32>(x,q,w,32+lane/16);
    } else {
        run<Wide,true,4,32>(x,q,w,32+lane/16);
        reorder<16,256>(x,scratch,lane);
        run<Wide,true,4,2>(x,q,w,2+lane/256);
        reorder<256,512>(x,scratch,lane);
        run<Wide,true,1,1>(x,q,w,1);
    }
    #pragma unroll
    for (int i=0; i<16; ++i) dst[pos+i*32*4096] = Inverse ? reduce(x[i],q) : x[i];
}

template<bool Wide>
__global__ void __launch_bounds__(256,3) middle(U* data, const uint2* table) {
    __shared__ U scratch[4096];
    const int lane = threadIdx.x;
    const int field = blockIdx.y+(Wide ? 0 : 2);
    const int physical = paired_row(blockIdx.x);
    const int row = row_start(physical);
    const int pos = field*size+physical*4096+lane;
    const uint2* w = table+field*length;
    const U q = w[0].x;
    U x[16];
    #pragma unroll
    for (int i=0; i<16; ++i) x[i] = data[pos+i*256];
    run<Wide,false,4,512>(x,q,w,row);
    reorder<256,16>(x,scratch,lane);
    run<Wide,false,4,8192>(x,q,w,row*16+lane/16);
    reorder<16,1>(x,scratch,lane);
    const int start = row*256+lane;
    run<Wide,false,3,131072>(x,q,w,start);
    fold<Wide>(x,q,w,start);
    run<Wide,true,3,131072>(x,q,w,start);
    reorder<1,16>(x,scratch,lane);
    run<Wide,true,4,8192>(x,q,w,row*16+lane/16);
    reorder<16,256>(x,scratch,lane);
    run<Wide,true,4,512>(x,q,w,row);
    #pragma unroll
    for (int i=0; i<16; ++i) data[pos+i*256] = x[i];
}
#endif
} // namespace detail

#if defined(__CUDACC__) || defined(__CUDA__)
// Field-major arrays of words entries. The input d/R^2 is canonical.
// Squaring, one Montgomery reduction and the unnormalized inverse give
// (n/2)*c/R^5, canonical in each field. The caller checks launch errors.
inline void square(const U* input, U* work, const uint2* table) {
    detail::columns<true,false><<<dim3(256,2),512>>>(work,input,table);
    detail::columns<false,false><<<dim3(256,9),512>>>(work,input,table);
    detail::middle<true><<<dim3(512,2),256>>>(work,table);
    detail::middle<false><<<dim3(512,9),256>>>(work,table);
    detail::columns<true,true><<<dim3(256,2),512>>>(work,work,table);
    detail::columns<false,true><<<dim3(256,9),512>>>(work,work,table);
}
#endif
} // namespace dither_transform

#undef DITHER_INLINE
