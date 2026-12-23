#pragma once

#include <cooperative_groups.h>
#include "gfn_pair_transform.cuh"
#include "gfn_dither_carry.cuh"

namespace ring {
using U = uint32_t;
using S = int32_t;
using I = int64_t;
using dither_carry::Lift;
using dither_carry::Quotient;
using dither_carry::Slope;
using pair_transform::Bank;

constexpr int threads = 512;
constexpr int fields = pair_transform::fields;
constexpr int width = 32;
constexpr int pitch = 4096;
constexpr int rows = 512;
constexpr int tiles = pitch/width;
constexpr int length = pitch*rows;
constexpr int plane = width*rows;
constexpr int slots = 3;
constexpr int scratch_words = slots*fields*plane;
constexpr int column_blocks = 2*fields;
constexpr int warps = threads/32;
constexpr int blocks = 2*column_blocks+rows/warps;
static_assert(blocks == 76 && length == dither_carry::size && length == pair_transform::size);
static_assert(fields == dither_carry::fields && warps == 16 && tiles == 128);

// Positions 0..511 carry intra-warp values. Each row end goes into
// one of two additional banks, alternated after the grid barrier.
struct CarryStorage {
    static constexpr int entries = threads+2*warps;
    I hi[entries], lo[entries];
    S words[fields][entries];
};

union Storage {
    S column[8192];
    CarryStorage carry;
};
static_assert(sizeof(CarryStorage) == 32640 && sizeof(Storage) == 32768);

__device__ __forceinline__ void save_slope(CarryStorage& a, int p, Slope x) {
    a.hi[p] = x.hi;
    a.lo[p] = x.lo;
}

__device__ __forceinline__ void save_z(CarryStorage& a, int p, const Quotient& z) {
    #pragma unroll
    for (int j=0; j<fields; ++j) a.words[j][p] = z.z[j];
}

template<int A>
__device__ __forceinline__ void initialize(const U* work, const uint16_t* draws,
                                          CarryStorage& a, int first_row) {
    // One lane pair computes the last two lifts of the preceding row.
    // Only the odd lane supplies a quotient. Even at the wrap its
    // logical index is positive. The first output applies both signs.
    const int lane = threadIdx.x;
    if (lane < 32) {
        const int row = first_row+lane/2;
        const U index = (U(row*pitch)-2+(lane&1))&(length-1);
        Lift x;
        const Slope s = dither_carry::lift<true,A>(work,nullptr,length,index,x);
        save_slope(a,lane,s);
        __syncwarp(0xffffffffu);
        if (lane&1) {
            const Slope prior{a.hi[lane-1],a.lo[lane-1]};
            const auto z = dither_carry::quotient<true,A>(x,prior,index,draws[index]);
            const int edge = threads+warps+lane/2;
            save_slope(a,edge,s);
            save_z(a,edge,z);
        }
    }
    __syncthreads();
}

template<int A>
__device__ __forceinline__ void advance(U* work, U* current, const uint16_t* draws,
                                       CarryStorage& a, int first_row, int t) {
    const int lane = threadIdx.x;
    const int warp = lane/32;
    const int col = lane%32;
    const int row = first_row+warp;
    const int local = row*width+col;
    const int index = row*pitch+t*width+col;
    const int edge = threads+(t&1)*warps+warp;
    const int out = col == 31 ? edge : lane;
    const int prior = col == 0 ? (edge^warps) : lane-1;
    Lift x;
    const bool held = t == tiles-1;
    const Slope s = dither_carry::lift<true,A>(held ? work : current,nullptr,
                                               held ? length : plane,held ? index : local,x);
    save_slope(a,out,s);
    // All in-place reads by these 16 rows precede the final writes.
    __syncthreads();
    const Slope prev{a.hi[prior],a.lo[prior]};
    const auto z = dither_carry::quotient<true,A>(x,prev,index,draws[index]);
    save_z(a,out,z);
    __syncthreads();
    Quotient previous;
    #pragma unroll
    for (int j=0; j<fields; ++j) previous.z[j] = a.words[j][prior];
    dither_carry::emit_at<A>(x,z,previous,current,plane,index,local);
}

template<int A>
__global__ void __launch_bounds__(threads,2) pipeline(
        U* work, U* scratch, const Bank* roots, const uint16_t* draws) {
    static_assert(A == 1 || A == 3);
    __shared__ Storage a;
    const auto grid = cooperative_groups::this_grid();
    const int id = blockIdx.x;
    // Roles are fixed for each block. No role exits before the last grid barrier.
    #pragma unroll 1
    for (int epoch=0; epoch<tiles+2; ++epoch) {
        if (epoch) grid.sync();
        if (id < 2*column_blocks) {
            const bool invert = id < column_blocks;
            const int piece = invert ? id : id-column_blocks;
            const int field = piece/2;
            const int half = 16*(piece&1);
            U* wide = work+field*length+half;
            const Bank* bank = roots+field;
            if (invert && epoch < tiles-1) {
                U* narrow = scratch+((epoch%slots)*fields+field)*plane+half;
                pair_transform::detail::ring_columns<true,false>(
                    narrow,wide+epoch*width,bank,a.column);
            } else if (!invert && epoch == 0) {
                U* last = wide+(tiles-1)*width;
                pair_transform::detail::ring_columns<true,true>(last,last,bank,a.column);
            } else if (!invert && epoch >= 2) {
                const int t = epoch-2;
                const U* narrow = scratch+((t%slots)*fields+field)*plane+half;
                pair_transform::detail::ring_columns<false,false>(
                    wide+t*width,narrow,bank,a.column);
            }
        } else if (epoch >= 1 && epoch <= tiles) {
            const int first_row = (id-2*column_blocks)*warps;
            if (epoch == 1) initialize<A>(work,draws,a.carry,first_row);
            const int t = epoch-1;
            advance<A>(work,scratch+(t%slots)*fields*plane,draws,a.carry,first_row,t);
        }
    }
}
} // namespace ring
