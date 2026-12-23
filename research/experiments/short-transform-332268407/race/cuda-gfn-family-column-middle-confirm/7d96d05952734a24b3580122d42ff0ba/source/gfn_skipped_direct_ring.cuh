#pragma once
#include <gfn_discovery_direct_carry.cuh>
#if defined(__CUDA__) || defined(__CUDACC__)
#include <cooperative_groups.h>
#include <gfn_skipped_pair_transform.cuh>
#define RING_STEP __device__ __forceinline__
#else
#define RING_STEP inline
#endif

namespace folded_ring {
using direct::S;
using direct::U;
constexpr int threads = 512, fields = 11, width = 32;
constexpr int pitch = 4096, rows = 512;
constexpr int tiles = pitch/width, length = rows*pitch, plane = rows*width;
constexpr int warps = threads/width, blocks = 40;

struct alignas(16) Four { S a, b, c, d; };
struct alignas(8) Two { S e, f; };

struct CarryStorage {
    Four first[33*warps];
    Two last[33*warps];
    S seed[warps];
};

union Storage {
    S column[8192];
    CarryStorage carry;
};

RING_STEP void put(CarryStorage& state, int i, const S* words) {
    state.first[i] = {words[0],words[1],words[2],words[3]};
    state.last[i] = {words[4],words[5]};
}

RING_STEP S initial_edge(const CarryStorage& state, int lane) {
    return state.seed[lane/width];
}

template<int A>
RING_STEP void initialize(const U* work, const uint16_t* draws,
                          CarryStorage& state, int first, S& edge, const uint8_t* parity) {
    const int lane = threadIdx.x%threads;
    if (lane<32) {
        const int row = first+lane/2;
        const U local = (U(row*width)-2+(lane&1))&(plane-1);
        const U index = (U(row*pitch)-2+(lane&1))&(length-1);
        auto x = direct::recover<A>(work+(tiles-1)*fields*plane+local,plane,parity,index);
        S previous[6];
        #pragma unroll
        for (int j=0; j<6; ++j)
            previous[j] = __shfl_sync(0xffffffffu,x.sent[j],lane^1);
        if (lane&1) {
            S h = direct::project<A>(x,previous,draws[index]).h;
            // The predecessor of digit -1 is still in the same row.
            // Both transfers change sign only after computing its h.
            if (!row) {
                #pragma unroll
                for (int j=0; j<6; ++j) x.sent[j] = S(0u-U(x.sent[j]));
                h = S(0u-U(h));
            }
            put(state,33*(lane/2),x.sent);
            state.seed[lane/2] = h;
        }
    }
    asm volatile("barrier.sync 2, 512;" ::: "memory");
    edge = initial_edge(state,lane);
}

template<int A>
RING_STEP void advance(U* work, const uint16_t* draws, CarryStorage& state,
                       int first, int t, S& edge, const uint8_t* parity, uint8_t* next) {
    const int lane = threadIdx.x%threads;
    const int warp = lane/width, col = lane%width;
    const int row = first+warp;
    const int index = row*pitch+t*width+col;
    U* current = work+t*fields*plane+row*width+col;
    const auto x = direct::recover<A>(current,plane,parity,index);
    // Traverse the same 33 slots in opposite directions on successive tiles.
    const int flip = t&1;
    const int base = 33*warp+(col^(31*flip));
    put(state,base+1-flip,x.sent);
    __syncwarp(0xffffffffu);
    const Four a = state.first[base+flip];
    const Two b = state.last[base+flip];
    const S previous[6] = {a.a,a.b,a.c,a.d,b.e,b.f};
    auto y = direct::project<A>(x,previous,draws[index]);
    const S h = __shfl_sync(0xffffffffu,col==31 ? edge : y.h,(col+31)&31);
    edge = y.h;
    next[index] = direct::emit<A>(y,h,current,plane);
}

#if defined(__CUDA__) || defined(__CUDACC__)
using folded_transform::Bank;
static_assert(folded_transform::size==length && folded_transform::fields==fields);
#endif
} // namespace folded_ring
#undef RING_STEP
