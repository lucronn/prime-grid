// Two-column boundary for the signed d=484 generalized Fermat test.
#pragma once
#include <gfn_pair_transform.cuh>
#include <gfn_discovery_direct_carry.cuh>
#if defined(__CUDACC__) || defined(__CUDA__)
#include <cooperative_groups.h>
#define PAIR_STEP __device__ __forceinline__
#else
#define PAIR_STEP inline
#endif

namespace paired_exterior {
using direct::S;
using direct::U;
using pair_transform::Bank;
namespace tr = pair_transform::detail;
using tr::ColumnWords;

constexpr int rows = 512, columns_per_row = 4096, fields = 11;
constexpr int group = 2*rows, length = rows*columns_per_row;
constexpr int blocks = 40, threads = 1024;
static_assert(length==pair_transform::size && fields==pair_transform::fields);

struct Storage {
    U data[group*fields];
    S edge[7][rows];
};
constexpr int shared_bytes = sizeof(Storage);
static_assert(shared_bytes==59392);

PAIR_STEP int begin_strip(int block) {
    return 2*(51*block+(block<8 ? block : 8));
}

// A line stores eight rows and four columns of one field. Each vector
// in the middle addresses two adjacent physical rows at the same column.
PAIR_STEP int image(int field, int row, int col) {
    const int line = (col/4)*64+row/8;
    const int sector = 2*((row/4)&1)+((col/2)&1);
    return field*length+32*line+8*sector+4*(col&1)+(row&3);
}

// Two warps per field, with lane bit four selecting the shuffle partner.
PAIR_STEP int logical(int tx) {
    const int row = 16*(tx/32)+2*((tx%16)/2)+(tx/16)%2;
    return 16*row+(tx&1);
}

template<int Stride>
PAIR_STEP int transpose(int lane, int digit) {
    const int raw = (16*(lane/Stride)+digit)*Stride+lane%Stride;
    const int row = raw/16;
    return 2*(row^(((row>>4)^(row>>8))&15))+(raw&1);
}

PAIR_STEP int handoff(int row, int col) {
    return transpose<256>(16*(row&31)+col,row>>5);
}

// The outer transpose and the handoff own exactly the same set of
// addresses in each thread. The inner transpose reuses that same slab.
#include "paired_phase.inc"

PAIR_STEP int edge_slot(int row) {
    return 16*(row%32)+row/32;
}

PAIR_STEP int side(int index) {
    const int row = index/columns_per_row, col = index%columns_per_row;
    return group*(col/2)+32*(row%32)+16*(col&1)+2*((row/32)%8)+row/256;
}

PAIR_STEP U diagonal(const uint8_t* parity, int index) {
    if (index&1) return 0;
    // The aligned 16-bit load includes both halves of the old parity image.
    uint16_t pair;
    __builtin_memcpy(&pair,__builtin_assume_aligned(parity+side(index/2),2),2);
    return (pair^(pair>>8))&1u;
}

PAIR_STEP int carry_row(int lane) {
    return lane/32+32*((lane/2)%16);
}

template<int A>
PAIR_STEP void bootstrap(Storage& state, int first, const uint16_t* draws,
                         const uint8_t* old, int lane) {
    const int row = carry_row(lane);
    const int col = lane&1;
    const int index = (row*columns_per_row+first-2+col)&(length-1);
    const U* input = state.data+handoff(index/columns_per_row,col);
    const auto x = direct::resident_recover<A>(input,group,diagonal(old,index));
    S previous[6];
    #pragma unroll
    for (int j=0; j<6; ++j) previous[j] = S(__shfl_xor_sync(0xffffffffu,U(x.sent[j]),1));
    if (col) {
        const S h = direct::project<A>(x,previous,draws[side(index)]).h;
        const bool wrap = index==length-1;
        const int k = edge_slot(row);
        #pragma unroll
        for (int j=0; j<6; ++j) state.edge[j][k] = wrap ? -x.sent[j] : x.sent[j];
        state.edge[6][k] = wrap ? -h : h;
    }
}

// The odd lane forwards its saved edge to the even lane, then retains
// its current edge for the next pair. Only the odd lane touches saved.
PAIR_STEP S predecessor(S word, S& saved, int col) {
    S send = word;
    if (col) {
        send = saved;
        saved = word;
    }
    return S(__shfl_xor_sync(0xffffffffu,U(send),1));
}

template<int A>
PAIR_STEP void advance(Storage& state, int first, const uint16_t* draws,
                       const uint8_t* old, uint8_t* next, int lane) {
    const int row = carry_row(lane);
    const int col = lane&1;
    const int index = row*columns_per_row+first+col;
    U* current = state.data+handoff(row,col);
    const auto x = direct::resident_recover<A>(current,group,diagonal(old,index));
    const int k = edge_slot(row);
    S previous[6];
    #pragma unroll
    for (int j=0; j<6; ++j)
        previous[j] = predecessor(x.sent[j],state.edge[j][k],col);
    const int slot = side(index);
    auto y = direct::project<A>(x,previous,draws[slot]);
    const S h = predecessor(y.h,state.edge[6][k],col);
    next[slot] = direct::emit<A>(y,h,current,group);
}

#if defined(__CUDACC__) || defined(__CUDA__)
template<bool Before, bool Inverse>
PAIR_STEP void columns(U* work, const Bank* roots, Storage& state, int first) {
    const int tx = threadIdx.x, field = tx/64;
    if (field<fields)
        phase<Before,Inverse>(work+field*length,state.data+field*group,
                              roots+field,logical(tx%64),first);
}

// Launch on 40 cooperative blocks with shared_bytes of dynamic shared
// memory. Work is in place. Draws and the two distinct parity images use side().
template<int A>
__global__ void __launch_bounds__(threads,1) pipeline(
        U* work, const Bank* roots, const uint16_t* draws, const uint8_t* old, uint8_t* next) {
    static_assert(A==1 || A==3);
    extern __shared__ Storage shared[];
    Storage& state = shared[0];
    const int start = begin_strip(blockIdx.x);
    const int stop = begin_strip(blockIdx.x+1);
    const int prior = (start-2)&(columns_per_row-1);
    columns<true,true>(work,roots,state,prior);
    __syncthreads();
    columns<false,true>(work,roots,state,prior);
    __syncthreads();
    bootstrap<A>(state,start,draws,old,threadIdx.x);
    // Every strip must have read its halo before any strip writes work.
    cooperative_groups::this_grid().sync();

    #pragma unroll 1
    for (int first=start; first<stop; first+=2) {
        columns<true,true>(work,roots,state,first);
        __syncthreads();
        columns<false,true>(work,roots,state,first);
        __syncthreads();
        advance<A>(state,first,draws,old,next,threadIdx.x);
        __syncthreads();
        columns<true,false>(work,roots,state,first);
        __syncthreads();
        // Each lane reads exactly the slots it will reuse in the next inverse.
        columns<false,false>(work,roots,state,first);
    }
}

// Disjoint buffers, old tiled field order to paired order or its reverse.
// Grid (128,64,11), 256 threads. One CTA converts eight rows by 32 columns.
template<bool Unpack>
__global__ void __launch_bounds__(256) convert_image(U* dst, const U* src) {
    __shared__ U tile[256];
    const int warp = threadIdx.x/32, lane = threadIdx.x%32;
    const int row = 8*blockIdx.y, first = 32*blockIdx.x, field = blockIdx.z;
    const int t = 4*(lane/16)+lane%4, col = 4*warp+(lane/4)%4;
    const int original = (blockIdx.x*fields+field)*16384+32*(row+warp)+lane;
    const int packed = image(field,row+t,first+col);
    const int a = 32*warp+(lane^(4*warp));
    const int b = 32*t+(col^(4*t));
    tile[Unpack ? b : a] = src[Unpack ? packed : original];
    __syncthreads();
    dst[Unpack ? original : packed] = tile[Unpack ? a : b];
}

// Grid (128,32), 512 threads. Draw and parity conversions use 16 rows
// spaced by 32, one warp per old row or per new adjacent column pair.
template<bool Unpack, class T>
__global__ void __launch_bounds__(512) convert_side(T* dst, const T* src) {
    static_assert(sizeof(T)==1 || sizeof(T)==2);
    __shared__ U tile[512];
    const int warp = threadIdx.x/32, lane = threadIdx.x%32;
    const int row = blockIdx.y, first = 32*blockIdx.x;
    const int t = 8*(lane&1)+(lane%16)/2, col = 2*warp+lane/16;
    const int original = (row+32*warp)*columns_per_row+first+lane;
    const int packed = side((row+32*t)*columns_per_row+first+col);
    const int a = 32*warp+(lane^(2*warp));
    const int b = 32*t+(col^(2*t));
    tile[Unpack ? b : a] = src[Unpack ? packed : original];
    __syncthreads();
    dst[Unpack ? original : packed] = T(tile[Unpack ? a : b]);
}
#endif
} // namespace paired_exterior

#undef PAIR_STEP
