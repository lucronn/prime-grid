#pragma once

#include <stdint.h>

// Include after the original lazy::Shoup definition. The first 512 roots
// are in ordinary (unpacked) order in every field's table.
namespace gfn_strip {

template<int Stride, int Width>
__device__ __forceinline__ int column_slot(int lane, int i) {
    constexpr int span = Stride*Width;
    const int index = (8*(lane/span)+i)*span + lane%span;
    // Fold high bits into the bank number for both column widths.
    return index ^ (index >> 3);
}

template<int From, int To, int Width>
__device__ __forceinline__ void column_reorder(uint32_t* x, uint32_t* scratch, int lane) {
    __syncthreads();
    if (lane < 64*Width) {
        #pragma unroll
        for (int i=0; i<8; ++i) scratch[column_slot<From,Width>(lane,i)] = x[i];
    }
    __syncthreads();
    if (lane < 64*Width) {
        #pragma unroll
        for (int i=0; i<8; ++i) x[i] = scratch[column_slot<To,Width>(lane,i)];
    }
}

template<int Stride, bool Inverse>
__device__ __forceinline__ void column_radix8(uint32_t* x, lazy::Shoup field,
                                              const uint2* w, int row) {
    constexpr int base = 64/Stride;
    const int group = row/Stride;
    #pragma unroll
    for (int pass=0; pass<3; ++pass) {
        const int depth = Inverse ? 2-pass : pass;
        const int half = 4 >> depth;
        const int span = base << depth;
        #pragma unroll
        for (int sub=0; sub<(1<<depth); ++sub) {
            const int offset = (group << depth) + sub;
            // The opposite root is -1/w, matching the inverse subtraction.
            const uint2 root = w[Inverse ? 2*span-1-offset : span+offset];
            #pragma unroll
            for (int i=0; i<half; ++i) {
                const int j = 2*sub*half+i;
                field.apply<Inverse>(x[j],x[j+half],root);
            }
        }
    }
}

// All 512 lanes enter even for a two-column halo. The first 64*Width
// lanes own rows lane/Width + 64*i in column lane%Width at both ends.
// Between forward and inverse, physical row r is logical 8*(r%64)+r/64.
// Inverse outputs are unnormalized representatives below 2q.
template<int Width, bool Inverse>
__device__ __forceinline__ void columns(uint32_t* x, uint32_t q, const uint2* w,
                                        uint32_t* scratch, int lane) {
    static_assert(Width == 2 || Width == 8);
    const bool active = lane < 64*Width;
    const int row = lane/Width;
    const lazy::Shoup field(q);
    constexpr int first = Inverse ? 1 : 64;
    constexpr int last = Inverse ? 64 : 1;
    if (active) column_radix8<first,Inverse>(x,field,w,row);
    column_reorder<first,8,Width>(x,scratch,lane);
    if (active) column_radix8<8,Inverse>(x,field,w,row);
    column_reorder<8,last,Width>(x,scratch,lane);
    if (active) column_radix8<last,Inverse>(x,field,w,row);
}

} // namespace gfn_strip
