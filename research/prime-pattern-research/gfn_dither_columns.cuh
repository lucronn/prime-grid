#pragma once

#include "gfn_dither_transform.cuh"

#if defined(__CUDACC__) || defined(__CUDA__)
#define COLUMN_INLINE __device__ __forceinline__
#else
#define COLUMN_INLINE inline
#endif

namespace dither_columns {
using dither_transform::U;
#if !defined(__CUDACC__) && !defined(__CUDA__)
using dither_transform::uint2;
#endif
namespace arithmetic = dither_transform::detail;

constexpr int threads = 256;
constexpr int width = 16;
constexpr int pitch = 4096;
constexpr int tile = 512*width;

struct Lane {
    U x[2][16];
};

// Natural row (i,s,h) and physical middle row (i,h,s).
// The latter encodes logical row (h,s,i) for the existing middle kernel.
template<bool Middle>
COLUMN_INLINE int offset(int lane, int s, int i) {
    const int h = lane/width;
    const int row = 32*i+(Middle ? 2*h+s : 16*s+h);
    return row*pitch+lane%width;
}

// Exchange the four-bit indices i and h. The low row bit of each
// adjacent half warp must differ on both sides of the shared transpose.
template<bool Swapped>
COLUMN_INLINE int slot(int lane, int s, int i) {
    const int h = lane/width;
    const int row = (Swapped ? 32*h+i : 32*i+h)+16*s;
    return (row^((row>>5)&1))*width+lane%width;
}

template<bool Wide, bool Inverse>
COLUMN_INLINE void outer(Lane& values, U q, const uint2* w) {
    #pragma unroll
    for (int s=0; s<2; ++s)
        arithmetic::run<Wide,Inverse,4,1>(values.x[s],q,w,1);
}

template<bool Wide, bool Inverse>
COLUMN_INLINE void inner(Lane& values, int h, U q, const uint2* w) {
    const uint2 root = w[Inverse ? 31-h : 16+h];
    if constexpr (Inverse) {
        #pragma unroll
        for (int s=0; s<2; ++s)
            arithmetic::run<Wide,true,4,32>(values.x[s],q,w,32+2*h+s);
    }
    #pragma unroll
    for (int i=0; i<16; ++i)
        arithmetic::butterfly<Wide,Inverse>(values.x[0][i],values.x[1][i],root,q);
    if constexpr (!Inverse) {
        #pragma unroll
        for (int s=0; s<2; ++s)
            arithmetic::run<Wide,false,4,32>(values.x[s],q,w,32+2*h+s);
    }
}

template<bool Wide, bool Inverse>
COLUMN_INLINE void scatter(U* scratch, const U* src, const uint2* w, int lane) {
    Lane values;
    #pragma unroll
    for (int s=0; s<2; ++s) {
        #pragma unroll
        for (int i=0; i<16; ++i)
            values.x[s][i] = src[offset<Inverse>(lane,s,i)];
    }
    if constexpr (Inverse) inner<Wide,true>(values,lane/width,w[0].x,w);
    else outer<Wide,false>(values,w[0].x,w);
    #pragma unroll
    for (int s=0; s<2; ++s) {
        #pragma unroll
        for (int i=0; i<16; ++i)
            scratch[slot<Inverse>(lane,s,i)] = values.x[s][i];
    }
}

template<bool Wide, bool Inverse, bool Lazy>
COLUMN_INLINE void gather(U* dst, const U* scratch, const uint2* w, int lane) {
    Lane values;
    #pragma unroll
    for (int s=0; s<2; ++s) {
        #pragma unroll
        for (int i=0; i<16; ++i)
            values.x[s][i] = scratch[slot<!Inverse>(lane,s,i)];
    }
    const U q = w[0].x;
    if constexpr (Inverse) outer<Wide,true>(values,q,w);
    else inner<Wide,false>(values,lane/width,q,w);
    #pragma unroll
    for (int s=0; s<2; ++s) {
        #pragma unroll
        for (int i=0; i<16; ++i) {
            const U x = values.x[s][i];
            constexpr bool canonical = Inverse && (Wide || !Lazy);
            dst[offset<!Inverse>(lane,s,i)] = canonical ? arithmetic::reduce(x,q) : x;
        }
    }
}

#if defined(__CUDACC__) || defined(__CUDA__)
template<bool Wide, bool Inverse, bool Lazy>
__global__ void __launch_bounds__(threads,2) columns(
        U* dst, const U* src, const uint2* table) {
    __shared__ U scratch[tile];
    const int field = blockIdx.y+(Wide ? 0 : 2);
    const int base = field*dither_transform::size+blockIdx.x*width;
    const uint2* w = table+field*dither_transform::length;
    scatter<Wide,Inverse>(scratch,src+base,w,threadIdx.x);
    __syncthreads();
    gather<Wide,Inverse,Lazy>(dst+base,scratch,w,threadIdx.x);
}

// Lazy is valid only with a carry accepting narrow inputs in [0,2q).
template<bool Lazy=false>
inline void square(const U* input, U* work, const uint2* table) {
    columns<true,false,false><<<dim3(pitch/width,2),threads>>>(work,input,table);
    columns<false,false,false><<<dim3(pitch/width,9),threads>>>(work,input,table);
    arithmetic::middle<true><<<dim3(512,2),256>>>(work,table);
    arithmetic::middle<false><<<dim3(512,9),256>>>(work,table);
    columns<true,true,false><<<dim3(pitch/width,2),threads>>>(work,work,table);
    columns<false,true,Lazy><<<dim3(pitch/width,9),threads>>>(work,work,table);
}
#else
template<bool Wide, bool Inverse, bool Lazy=false>
void replay(U* data, const uint2* w) {
    U scratch[tile];
    for (int start=0; start<pitch; start+=width) {
        for (int lane=0; lane<threads; ++lane)
            scatter<Wide,Inverse>(scratch,data+start,w,lane);
        for (int lane=0; lane<threads; ++lane)
            gather<Wide,Inverse,Lazy>(data+start,scratch,w,lane);
    }
}
#endif
} // namespace dither_columns

#undef COLUMN_INLINE
