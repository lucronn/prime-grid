#pragma once

#include "gfn_dither_shuffle.cuh"

#if defined(__CUDACC__) || defined(__CUDA__)
#define GFN_SCALAR_INLINE __device__ __forceinline__
#else
#define GFN_SCALAR_INLINE inline
#endif

namespace gfn_shuffle_scalar {
using dither_transform::U;
#if !defined(__CUDACC__) && !defined(__CUDA__)
using dither_transform::uint2;
#endif
namespace arithmetic = dither_transform::detail;
namespace layout = dither_shuffle;
using layout::threads;
using layout::width;

// Keep the register file flat. Only global, shared and root-table addresses
// cross helper boundaries. No lane object is indexed or passed by reference.
struct Words {
    U x0, x1, x2, x3, x4, x5, x6, x7;
    U x8, x9, x10, x11, x12, x13, x14, x15;
};

template<bool Wide, bool Inverse>
GFN_SCALAR_INLINE uint2 pair(U a, U b, uint2 root, U q) {
    arithmetic::butterfly<Wide,Inverse>(a,b,root,q);
    return {a,b};
}

// One layer connects registers differing in one bit. The inverse visits
// both the layers and the roots within a layer in the opposite order.
template<bool Wide, bool Inverse, int Distance>
GFN_SCALAR_INLINE Words layer(Words x, U q, const uint2* w, int first) {
    constexpr int groups = 8/Distance;
    const int base = first*groups;
#define GFN_PAIR(left, right, group) do {                                      \
        const int index = base + (Inverse ? groups-1-group : group);           \
        const uint2 result = pair<Wide,Inverse>(x.left,x.right,w[index],q);    \
        x.left = result.x;                                                     \
        x.right = result.y;                                                    \
    } while (false)
    if constexpr (Distance==8) {
        GFN_PAIR(x0,x8,0);  GFN_PAIR(x1,x9,0);  GFN_PAIR(x2,x10,0); GFN_PAIR(x3,x11,0);
        GFN_PAIR(x4,x12,0); GFN_PAIR(x5,x13,0); GFN_PAIR(x6,x14,0); GFN_PAIR(x7,x15,0);
    } else if constexpr (Distance==4) {
        GFN_PAIR(x0,x4,0);  GFN_PAIR(x1,x5,0);  GFN_PAIR(x2,x6,0);   GFN_PAIR(x3,x7,0);
        GFN_PAIR(x8,x12,1); GFN_PAIR(x9,x13,1); GFN_PAIR(x10,x14,1); GFN_PAIR(x11,x15,1);
    } else if constexpr (Distance==2) {
        GFN_PAIR(x0,x2,0);  GFN_PAIR(x1,x3,0);  GFN_PAIR(x4,x6,1);   GFN_PAIR(x5,x7,1);
        GFN_PAIR(x8,x10,2); GFN_PAIR(x9,x11,2); GFN_PAIR(x12,x14,3); GFN_PAIR(x13,x15,3);
    } else {
        static_assert(Distance==1);
        GFN_PAIR(x0,x1,0);  GFN_PAIR(x2,x3,1);   GFN_PAIR(x4,x5,2);   GFN_PAIR(x6,x7,3);
        GFN_PAIR(x8,x9,4);  GFN_PAIR(x10,x11,5); GFN_PAIR(x12,x13,6); GFN_PAIR(x14,x15,7);
    }
#undef GFN_PAIR
    return x;
}

template<bool Wide, bool Inverse, int Base>
GFN_SCALAR_INLINE Words four(Words x, U q, const uint2* w, int start) {
    static_assert(Base==1 || Base==32);
    const int first = Inverse ? 3*Base-1-start : start;
    x = layer<Wide,Inverse,Inverse ? 1 : 8>(x,q,w,first);
    x = layer<Wide,Inverse,Inverse ? 2 : 4>(x,q,w,first);
    x = layer<Wide,Inverse,Inverse ? 4 : 2>(x,q,w,first);
    return layer<Wide,Inverse,Inverse ? 8 : 1>(x,q,w,first);
}

template<bool Wide, bool Inverse>
GFN_SCALAR_INLINE Words fifth(Words x, U q, const uint2* w, int lane) {
    const int a = lane/(2*width);
    return layer<Wide,Inverse,8>(x,q,w,Inverse ? 31-a : 16+a);
}

// The register half unlike lane bit 3 crosses to the neighboring lane.
struct Half {
    U x0, x1, x2, x3, x4, x5, x6, x7;
};

GFN_SCALAR_INLINE Half outgoing(Words x, int lane) {
    // Scalar selects avoid a divergent branch around a whole-half copy.
    const bool upper = lane&width;
    return {upper ? x.x0 : x.x8,  upper ? x.x1 : x.x9,
            upper ? x.x2 : x.x10, upper ? x.x3 : x.x11,
            upper ? x.x4 : x.x12, upper ? x.x5 : x.x13,
            upper ? x.x6 : x.x14, upper ? x.x7 : x.x15};
}

GFN_SCALAR_INLINE Words receive(Words x, int lane, Half y) {
    const bool upper = lane&width;
    return {upper ? y.x0 : x.x0,  upper ? y.x1 : x.x1,
            upper ? y.x2 : x.x2,  upper ? y.x3 : x.x3,
            upper ? y.x4 : x.x4,  upper ? y.x5 : x.x5,
            upper ? y.x6 : x.x6,  upper ? y.x7 : x.x7,
            upper ? x.x8 : y.x0,  upper ? x.x9 : y.x1,
            upper ? x.x10 : y.x2, upper ? x.x11 : y.x3,
            upper ? x.x12 : y.x4, upper ? x.x13 : y.x5,
            upper ? x.x14 : y.x6, upper ? x.x15 : y.x7};
}

// Enumerate field names only at the two memory interfaces.
#define GFN_SCALAR_WORDS(op) \
    op(0) op(1) op(2) op(3) op(4) op(5) op(6) op(7) \
    op(8) op(9) op(10) op(11) op(12) op(13) op(14) op(15)

template<bool Shared, bool Inner>
GFN_SCALAR_INLINE int address(int lane, int i) {
    if constexpr (Shared) return layout::slot<Inner>(lane,i);
    return layout::offset(lane,i);
}

template<bool Shared, bool Inner>
GFN_SCALAR_INLINE Words load(const U* src, int lane) {
#define GFN_LOAD(i) src[address<Shared,Inner>(lane,i)],
    return {GFN_SCALAR_WORDS(GFN_LOAD)};
#undef GFN_LOAD
}

template<bool Shared, bool Inner, bool Canonical=false>
GFN_SCALAR_INLINE void store(U* dst, int lane, Words x, U q) {
#define GFN_STORE(i) dst[address<Shared,Inner>(lane,i)] = \
        Canonical ? arithmetic::reduce(x.x##i,q) : x.x##i;
    GFN_SCALAR_WORDS(GFN_STORE)
#undef GFN_STORE
}
#undef GFN_SCALAR_WORDS

#if defined(__CUDACC__) || defined(__CUDA__)
GFN_SCALAR_INLINE U shuffle(U word) {
    return __shfl_xor_sync(0xffffffffu,word,width);
}

GFN_SCALAR_INLINE Words exchange(Words x, int lane) {
    const Half send = outgoing(x,lane);
    const Half incoming = {shuffle(send.x0),shuffle(send.x1),shuffle(send.x2),shuffle(send.x3),
                           shuffle(send.x4),shuffle(send.x5),shuffle(send.x6),shuffle(send.x7)};
    return receive(x,lane,incoming);
}

template<bool Wide, bool Inverse, bool Lazy>
__global__ void __launch_bounds__(threads,3) columns(
        U* dst, const U* src, const uint2* table) {
    __shared__ U scratch[layout::tile];
    const int lane = threadIdx.x;
    const int field = blockIdx.y+(Wide ? 0 : 2);
    const int base = field*dither_transform::size+blockIdx.x*width;
    const uint2* w = table+field*dither_transform::length;
    const U q = w[0].x;
    const int row = 32+lane/width;
    Words x = load<false,false>(src+base,lane);
    if constexpr (Inverse) {
        x = four<Wide,true,32>(x,q,w,row);
        x = fifth<Wide,true>(exchange(x,lane),q,w,lane);
    } else {
        x = four<Wide,false,1>(x,q,w,1);
    }
    store<true,Inverse>(scratch,lane,x,q);
    __syncthreads();
    x = load<true,!Inverse>(scratch,lane);
    if constexpr (Inverse) {
        x = four<Wide,true,1>(x,q,w,1);
    } else {
        x = exchange(fifth<Wide,false>(x,q,w,lane),lane);
        x = four<Wide,false,32>(x,q,w,row);
    }
    store<false,false,Inverse && (Wide || !Lazy)>(dst+base,lane,x,q);
}

template<bool Lazy=false>
inline void square(const U* input, U* work, const uint2* table) {
    constexpr int blocks = layout::pitch/width;
    columns<true,false,false><<<dim3(blocks,2),threads>>>(work,input,table);
    columns<false,false,false><<<dim3(blocks,9),threads>>>(work,input,table);
    arithmetic::middle<true><<<dim3(512,2),256>>>(work,table);
    arithmetic::middle<false><<<dim3(512,9),256>>>(work,table);
    columns<true,true,false><<<dim3(blocks,2),threads>>>(work,work,table);
    columns<false,true,Lazy><<<dim3(blocks,9),threads>>>(work,work,table);
}
#endif
} // namespace gfn_shuffle_scalar

#undef GFN_SCALAR_INLINE
