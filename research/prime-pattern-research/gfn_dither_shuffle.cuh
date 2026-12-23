#pragma once

#include "gfn_dither_transform.cuh"

#if defined(__CUDACC__) || defined(__CUDA__)
#define SHUFFLE_INLINE __device__ __forceinline__
#else
#define SHUFFLE_INLINE inline
#endif

namespace dither_shuffle {
using dither_transform::U;
#if !defined(__CUDACC__) && !defined(__CUDA__)
using dither_transform::uint2;
#endif
namespace arithmetic = dither_transform::detail;
constexpr int threads = 256;
constexpr int width = 8;
constexpr int pitch = 4096;
constexpr int tile = 512*width;

struct Lane {
    U x[16];
};

SHUFFLE_INLINE int offset(int lane, int i) {
    return (32*i+lane/width)*pitch+lane%width;
}

// h = 2a+b. Bring two eighths of the same 32-row subtree to
// each lane so that the level-five butterflies can run locally.
template<bool Inner>
SHUFFLE_INLINE int slot(int lane, int i) {
    const int h = lane/width;
    const int row = Inner ? 32*(h/2)+16*(i/8)+8*(h%2)+i%8 : 32*i+h;
    return (row^((row>>3)&1)^((row>>4)&2))*width+lane%width;
}

template<bool Wide, bool Inverse>
SHUFFLE_INLINE void fifth(Lane& values, int lane, const uint2* w) {
    const int a = lane/(2*width);
    arithmetic::run<Wide,Inverse,1,16>(values.x,w[0].x,w,16+a);
}

template<bool Wide, bool Inverse>
SHUFFLE_INLINE void four(Lane& values, int lane, const uint2* w) {
    if constexpr (Inverse)
        arithmetic::run<Wide,true,4,32>(values.x,w[0].x,w,32+lane/width);
    else
        arithmetic::run<Wide,false,4,1>(values.x,w[0].x,w,1);
}

template<bool Inverse>
SHUFFLE_INLINE void store(U* scratch, const Lane& values, int lane) {
    #pragma unroll
    for (int i=0; i<16; ++i)
        scratch[slot<Inverse>(lane,i)] = values.x[i];
}

template<bool Inverse>
SHUFFLE_INLINE void load(Lane& values, const U* scratch, int lane) {
    #pragma unroll
    for (int i=0; i<16; ++i)
        values.x[i] = scratch[slot<!Inverse>(lane,i)];
}

template<bool Wide, bool Inverse, bool Lazy>
SHUFFLE_INLINE void finish(U* dst, Lane& values, int lane, const uint2* w) {
    const U q = w[0].x;
    if constexpr (Inverse)
        arithmetic::run<Wide,true,4,1>(values.x,q,w,1);
    else
        arithmetic::run<Wide,false,4,32>(values.x,q,w,32+lane/width);
    #pragma unroll
    for (int i=0; i<16; ++i) {
        constexpr bool canonical = Inverse && (Wide || !Lazy);
        const U x = values.x[i];
        dst[offset(lane,i)] = canonical ? arithmetic::reduce(x,q) : x;
    }
}

// Exchange the register half s with lane bit b. Only s != b moves.
SHUFFLE_INLINE U outgoing(const Lane& values, int lane, int k) {
    return lane&width ? values.x[k] : values.x[k+8];
}

SHUFFLE_INLINE void receive(Lane& values, int lane, int k, U incoming) {
    if (lane&width) values.x[k] = incoming;
    else values.x[k+8] = incoming;
}

#if defined(__CUDACC__) || defined(__CUDA__)
SHUFFLE_INLINE void exchange(Lane& values, int lane) {
    #pragma unroll
    for (int k=0; k<8; ++k) {
        const U incoming = __shfl_xor_sync(0xffffffffu,outgoing(values,lane,k),width);
        receive(values,lane,k,incoming);
    }
}

template<bool Wide, bool Inverse, bool Lazy>
__global__ void __launch_bounds__(threads,3) columns(
        U* dst, const U* src, const uint2* table) {
    __shared__ U scratch[tile];
    const int lane = threadIdx.x;
    const int field = blockIdx.y+(Wide ? 0 : 2);
    const int base = field*dither_transform::size+blockIdx.x*width;
    const uint2* w = table+field*dither_transform::length;
    Lane values;
    #pragma unroll
    for (int i=0; i<16; ++i) values.x[i] = src[base+offset(lane,i)];
    four<Wide,Inverse>(values,lane,w);
    if constexpr (Inverse) {
        exchange(values,lane);
        fifth<Wide,true>(values,lane,w);
    }
    store<Inverse>(scratch,values,lane);
    __syncthreads();
    load<Inverse>(values,scratch,lane);
    if constexpr (!Inverse) {
        fifth<Wide,false>(values,lane,w);
        exchange(values,lane);
    }
    finish<Wide,Inverse,Lazy>(dst+base,values,lane,w);
}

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
inline void exchange(Lane* lanes) {
    for (int k=0; k<8; ++k) {
        U snapshot[threads];
        for (int t=0; t<threads; ++t) snapshot[t] = outgoing(lanes[t],t,k);
        for (int t=0; t<threads; ++t) receive(lanes[t],t,k,snapshot[t^width]);
    }
}

template<bool Wide, bool Inverse, bool Lazy=false>
void replay(U* data, const uint2* w) {
    U scratch[tile];
    Lane lanes[threads];
    for (int start=0; start<pitch; start+=width) {
        for (int t=0; t<threads; ++t) {
            for (int i=0; i<16; ++i) lanes[t].x[i] = data[start+offset(t,i)];
            four<Wide,Inverse>(lanes[t],t,w);
        }
        if constexpr (Inverse) {
            exchange(lanes);
            for (int t=0; t<threads; ++t) fifth<Wide,true>(lanes[t],t,w);
        }
        for (int t=0; t<threads; ++t) store<Inverse>(scratch,lanes[t],t);
        for (int t=0; t<threads; ++t) load<Inverse>(lanes[t],scratch,t);
        if constexpr (!Inverse) {
            for (int t=0; t<threads; ++t) fifth<Wide,false>(lanes[t],t,w);
            exchange(lanes);
        }
        for (int t=0; t<threads; ++t)
            finish<Wide,Inverse,Lazy>(data+start,lanes[t],t,w);
    }
}
#endif
} // namespace dither_shuffle

#undef SHUFFLE_INLINE
