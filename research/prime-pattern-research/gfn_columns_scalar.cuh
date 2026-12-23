#pragma once

#include "gfn_dither_columns.cuh"
#include "gfn_shuffle_scalar.cuh"

#if defined(__CUDACC__) || defined(__CUDA__)
#define FLAT_INLINE __device__ __forceinline__
#else
#define FLAT_INLINE inline
#endif

namespace gfn_columns_scalar {
using dither_transform::U;
using gfn_shuffle_scalar::Words;
using gfn_shuffle_scalar::four;
#if !defined(__CUDACC__) && !defined(__CUDA__)
using dither_transform::uint2;
#endif
namespace layout = dither_columns;
namespace math = dither_transform::detail;

// Enumerate named members at compile time. No code takes a runtime index
// into either set of sixteen coefficients.
template<U Words::*... Member>
struct Registers {
    template<bool Gather, bool Inverse, int Side>
    FLAT_INLINE static Words read(const U* src, int lane) {
        int i = 0;
        const auto value = [&](int digit) {
            if constexpr (Gather) return src[layout::slot<!Inverse>(lane,Side,digit)];
            else return src[layout::offset<Inverse>(lane,Side,digit)];
        };
        Words x;
        ((x.*Member = value(i++)), ...);
        return x;
    }

    template<bool Wide, bool Gather, bool Inverse, int Side>
    FLAT_INLINE static void write(U* dst, int lane, U q, Words x) {
        int i = 0;
        const auto put = [&](int digit, U value) {
            if constexpr (Gather) {
                if constexpr (Wide && Inverse) value = math::reduce(value,q);
                dst[layout::offset<!Inverse>(lane,Side,digit)] = value;
            } else {
                dst[layout::slot<Inverse>(lane,Side,digit)] = value;
            }
        };
        (put(i++,x.*Member), ...);
    }

    // First pass writes the shared tile, second pass reads it. The
    // inverse exchanges the four-level and five-level sections.
    template<bool Wide, bool Inverse, bool Gather>
    FLAT_INLINE static void pass(U* dst, const U* src, const uint2* w, int lane) {
        Words a = read<Gather,Inverse,0>(src,lane);
        Words b = read<Gather,Inverse,1>(src,lane);
        const U q = w[0].x;
        if constexpr (Gather==Inverse) {
            a = four<Wide,Inverse,1>(a,q,w,1);
            b = four<Wide,Inverse,1>(b,q,w,1);
        } else {
            const int h = lane/layout::width;
            if constexpr (Inverse) {
                a = four<Wide,true,32>(a,q,w,32+2*h);
                b = four<Wide,true,32>(b,q,w,33+2*h);
            }
            const uint2 root = w[Inverse ? 31-h : 16+h];
            (math::butterfly<Wide,Inverse>(a.*Member,b.*Member,root,q), ...);
            if constexpr (!Inverse) {
                a = four<Wide,false,32>(a,q,w,32+2*h);
                b = four<Wide,false,32>(b,q,w,33+2*h);
            }
        }
        write<Wide,Gather,Inverse,0>(dst,lane,q,a);
        write<Wide,Gather,Inverse,1>(dst,lane,q,b);
    }
};

using Tile = Registers<&Words::x0,&Words::x1,&Words::x2,&Words::x3,
                       &Words::x4,&Words::x5,&Words::x6,&Words::x7,
                       &Words::x8,&Words::x9,&Words::x10,&Words::x11,
                       &Words::x12,&Words::x13,&Words::x14,&Words::x15>;

#if defined(__CUDACC__) || defined(__CUDA__)
template<bool Wide, bool Inverse>
__global__ void __launch_bounds__(layout::threads,2) columns(
        U* dst, const U* src, const uint2* table) {
    __shared__ U scratch[layout::tile];
    const int field = blockIdx.y+(Wide ? 0 : 2);
    const int base = field*dither_transform::size+blockIdx.x*layout::width;
    const uint2* w = table+field*dither_transform::length;
    Tile::pass<Wide,Inverse,false>(scratch,src+base,w,threadIdx.x);
    __syncthreads();
    Tile::pass<Wide,Inverse,true>(dst+base,scratch,w,threadIdx.x);
}

// The narrow inverse is deliberately deferred. Its consumer must
// accept both representatives of each narrow residue.
inline void square(const U* input, U* work, const uint2* table) {
    constexpr int blocks = layout::pitch/layout::width;
    columns<true,false><<<dim3(blocks,2),layout::threads>>>(work,input,table);
    columns<false,false><<<dim3(blocks,9),layout::threads>>>(work,input,table);
    math::middle<true><<<dim3(512,2),256>>>(work,table);
    math::middle<false><<<dim3(512,9),256>>>(work,table);
    columns<true,true><<<dim3(blocks,2),layout::threads>>>(work,work,table);
    columns<false,true><<<dim3(blocks,9),layout::threads>>>(work,work,table);
}
#else
template<bool Wide, bool Inverse>
void replay(U* data, const uint2* w) {
    U scratch[layout::tile];
    for (int start=0; start<layout::pitch; start+=layout::width) {
        for (int lane=0; lane<layout::threads; ++lane)
            Tile::pass<Wide,Inverse,false>(scratch,data+start,w,lane);
        for (int lane=0; lane<layout::threads; ++lane)
            Tile::pass<Wide,Inverse,true>(data+start,scratch,w,lane);
    }
}
#endif
} // namespace gfn_columns_scalar

#undef FLAT_INLINE
