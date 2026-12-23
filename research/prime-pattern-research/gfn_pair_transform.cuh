#pragma once

#if defined(__CUDACC__) || defined(__CUDA__)
#include <cuda_runtime.h>
#define PAIR_INLINE __device__ __forceinline__
#else
#define PAIR_INLINE inline
#endif

#include "gfn_oriented.cuh"
#include "gfn_dither_ntt.h"

namespace pair_transform {
using oriented::U;
using oriented::S;
using oriented::W;
using oriented::Root;
using oriented::primes;
constexpr int fields = 11;
constexpr int size = oriented::n;
constexpr int length = size/2;
constexpr int words = fields*size;
// Additional inverse roots for the first two levels of each local run.
constexpr int padding = 10;
constexpr int pitch = length+3*(2+32+512+8192+131072)+padding;
static_assert((pitch*sizeof(Root))%128 == 0);

namespace detail {
#if defined(__CUDACC__) || defined(__CUDA__)
__host__ __device__
#endif
inline constexpr int inverse_start(int base) {
    // The earlier runs have 3*(2 + 32 + ... + base/16) inverse entries.
    return length+(base-2)/5+(base>2 ? padding : 0);
}

inline void make_roots(Root* out, U q) {
    using dither_ntt::detail::power;
    const U root = dither_ntt::detail::root_of_order(size,q);
    std::vector<U> powers(length);
    out[0] = {S(q),0};
    powers[0] = 1;
    int base = 1;
    for (int span=1; span<length; span*=2) {
        const W factor = power(root,length/(2*span),q);
        for (int j=0; j<span; ++j) powers[span+j] = U(factor*powers[j]%q);
        if (span == 2 || span == 16*base) base = span;
        const int width = span/base;
        for (int j=0; j<span; ++j) {
            const int slot = span+(j%width)*base+j/width;
            const U w = powers[span+j];
            if (base>1 && width<=2) {
                const U reciprocal = q-powers[2*span-1-j];
                out[slot] = oriented::encode((j&2) ? reciprocal : w,q);
                const int reverse = inverse_start(base)+slot-base;
                out[reverse] = oriented::encode((j&1) ? w : reciprocal,q);
            } else {
                out[slot] = oriented::encode(w,q);
            }
        }
    }
}

// For a run beginning at t = start-Base, pre-exchange the halves if
// t&2, and both quarter pairs if t&1. At inverse exit only t&1 remains.
PAIR_INLINE int forward_mask(int t) { return (t&3)*4; }
PAIR_INLINE int inverse_mask(int t) { return (t&1)*8; }

template<bool Inverse, int Levels, int Base>
PAIR_INLINE void run(S* x, S q, const Root* table, int start) {
    const Root* normal = table+start;
    const Root* mirrored = table+(3*Base-1-start);
    #pragma unroll
    for (int pass=0; pass<Levels; ++pass) {
        const int depth = Inverse ? Levels-1-pass : pass;
        const int half = 8 >> depth;
        #pragma unroll
        for (int group=0; group<(1<<depth); ++group) {
            const int slot = ((1<<depth)-1+group)*Base;
            const int mirror = (2*((1<<depth)-1)-group)*Base;
            const bool direct = Base>1 && depth<2;
            const bool swap = depth>0 && (group&1);
            const bool reverse = group&2;
            constexpr int extra = Base>1 ? inverse_start(Base)-Base : 0;
            const Root w = (direct && Inverse) ? normal[extra+slot]
                : (!direct && (Inverse ? !swap : reverse)) ? mirrored[mirror] : normal[slot];
            #pragma unroll
            for (int i=0; i<half; ++i) {
                const int j = group*2*half+i;
                S& a = x[j];
                S& b = x[j+half];
                if constexpr (Inverse) {
                    if (direct) {
                        const S sum = oriented::reduce(a+b,q);
                        const S weighted = oriented::times(a-b,w,q);
                        a = swap ? weighted : sum;
                        b = swap ? sum : weighted;
                    } else if (swap) {
                        oriented::inverse<true>(a,b,w,q);
                    } else {
                        oriented::inverse<false>(a,b,w,q);
                    }
                } else {
                    if (!direct && reverse) oriented::forward<true>(a,b,w,q);
                    else oriented::forward<false>(a,b,w,q);
                }
            }
        }
    }
}

// Fuse the last forward split, both two-term squares and the first inverse.
// Each quartet shares the same two table entries across all three operations.
PAIR_INLINE void terminal(S* x, S q, const Root* table, int start) {
    const Root* normal = table+start;
    const Root* mirrored = table+(3*131072-1-start);
    #pragma unroll
    for (int group=0; group<4; ++group) {
        S* v = x+group*4;
        const Root w = normal[(3+group)*131072];
        const Root mirror = mirrored[(6-group)*131072];
        if (group&2) {
            oriented::forward<true>(v[0],v[2],mirror,q);
            oriented::forward<true>(v[1],v[3],mirror,q);
        } else {
            oriented::forward<false>(v[0],v[2],w,q);
            oriented::forward<false>(v[1],v[3],w,q);
        }
        if (group&1) {
            oriented::terminal<true,false>(v[0],v[1],mirror,q);
            oriented::terminal<true,true>(v[2],v[3],mirror,q);
            oriented::inverse<true>(v[0],v[2],w,q);
            oriented::inverse<true>(v[1],v[3],w,q);
        } else {
            oriented::terminal<false,false>(v[0],v[1],w,q);
            oriented::terminal<false,true>(v[2],v[3],w,q);
            oriented::inverse<false>(v[0],v[2],mirror,q);
            oriented::inverse<false>(v[1],v[3],mirror,q);
        }
    }
}

template<int Stride>
PAIR_INLINE int slot(int lane, int digit) {
    const int raw = (16*(lane/Stride)+digit)*Stride+lane%Stride;
    return raw^(raw>>4);
}

PAIR_INLINE int physical_row(int block) {
    return (block>>1)^((block&1) ? 511 : 0);
}

PAIR_INLINE int row_start(int physical) {
    return 512+(physical%32)*16+physical/32;
}

#if defined(__CUDACC__) || defined(__CUDA__)
template<int From, int To>
PAIR_INLINE void reorder(S* x, S* scratch, int lane, int from_mask, int to_mask) {
    const int store = slot<From>(lane,from_mask);
    const int load = slot<To>(lane,to_mask);
    __syncthreads();
    #pragma unroll
    for (int i=0; i<16; ++i) scratch[store^slot<From>(0,i)] = x[i];
    __syncthreads();
    #pragma unroll
    for (int i=0; i<16; ++i) x[i] = scratch[load^slot<To>(0,i)];
}

template<bool Inverse>
__global__ void __launch_bounds__(512,2) columns(U* dst, const U* src, const Root* roots) {
    __shared__ S scratch[8192];
    const int lane = threadIdx.x;
    const int field = blockIdx.y;
    const int pos = field*size+blockIdx.x*16+(lane/16)*4096+lane%16;
    const Root* table = roots+field*pitch;
    const S q = table[0].value;
    const int first = 2+lane/256;
    const int second = 32+lane/16;
    S x[16];
    #pragma unroll
    for (int i=0; i<16; ++i) x[i] = S(src[pos+i*32*4096]);
    if constexpr (!Inverse) {
        run<false,1,1>(x,q,table,1);
        reorder<512,256>(x,scratch,lane,0,forward_mask(first-2));
        run<false,4,2>(x,q,table,first);
        reorder<256,16>(x,scratch,lane,0,forward_mask(second));
        run<false,4,32>(x,q,table,second);
    } else {
        run<true,4,32>(x,q,table,second);
        reorder<16,256>(x,scratch,lane,inverse_mask(second),0);
        run<true,4,2>(x,q,table,first);
        reorder<256,512>(x,scratch,lane,inverse_mask(first),0);
        run<true,1,1>(x,q,table,1);
    }
    #pragma unroll
    for (int i=0; i<16; ++i) dst[pos+i*32*4096] = U(x[i]);
}

__global__ void __launch_bounds__(256,3) middle(U* data, const Root* roots) {
    __shared__ S scratch[4096];
    const int lane = threadIdx.x;
    const int field = blockIdx.y;
    const int physical = physical_row(blockIdx.x);
    const int row = row_start(physical);
    const int pos = field*size+physical*4096+lane;
    const Root* table = roots+field*pitch;
    const S q = table[0].value;
    const int sub = row*16+lane/16;
    const int start = row*256+lane;
    S x[16];
    #pragma unroll
    for (int i=0; i<16; ++i) x[i] = S(data[pos+(i^forward_mask(row))*256]);
    run<false,4,512>(x,q,table,row);
    reorder<256,16>(x,scratch,lane,0,forward_mask(sub));
    run<false,4,8192>(x,q,table,sub);
    reorder<16,1>(x,scratch,lane,0,forward_mask(start));
    run<false,2,131072>(x,q,table,start);
    terminal(x,q,table,start);
    run<true,2,131072>(x,q,table,start);
    reorder<1,16>(x,scratch,lane,inverse_mask(start),0);
    run<true,4,8192>(x,q,table,sub);
    reorder<16,256>(x,scratch,lane,inverse_mask(sub),0);
    run<true,4,512>(x,q,table,row);
    #pragma unroll
    for (int i=0; i<16; ++i) data[pos+(i^inverse_mask(row))*256] = U(x[i]);
}
#endif
} // namespace detail

inline std::vector<Root> roots() {
    std::vector<Root> table(fields*pitch);
    for (int j=0; j<fields; ++j) detail::make_roots(table.data()+j*pitch,primes[j]);
    return table;
}

#if defined(__CUDACC__) || defined(__CUDA__)
inline void square(const U* input, U* work, const Root* table) {
    detail::columns<false><<<dim3(256,fields),512>>>(work,input,table);
    detail::middle<<<dim3(512,fields),256>>>(work,table);
    detail::columns<true><<<dim3(256,fields),512>>>(work,work,table);
}
#endif
} // namespace pair_transform
#undef PAIR_INLINE
