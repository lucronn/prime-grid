// Included after the generated tile-major signed carry helpers.
#pragma once
namespace folded_ring {
constexpr int epochs = 142;
constexpr int words_per_block = 152;
constexpr int block_threads = 2*threads;
constexpr int shared_bytes = 2*sizeof(Storage);
static_assert(blocks==40 && block_threads==1024 && shared_bytes==65536);
static_assert(sizeof(Bank)==2831232 && sizeof(CarryStorage)==12736);
static_assert(fields==11 && width==32 && plane==16384 && tiles==128);

#if defined(__CUDACC__) || defined(__CUDA__)
#define OCTET_INLINE __device__ __forceinline__
alignas(32) static __constant__ U dispatch_words[2][blocks][words_per_block] =
#else
#define OCTET_INLINE inline
alignas(32) static constexpr U dispatch_words[2][blocks][words_per_block] =
#endif
{
#include "gfn_aligned_octet_dispatch.inc"
,
#include "gfn_family_column.inc"
}
;
static_assert(sizeof(dispatch_words)==48640);

struct Column {
    U* address;
    const Bank* bank;
    U action; // zero idle, one forward, two inverse
};

OCTET_INLINE Column decode(U word, U* work, const Bank* roots) {
    // The 11-bit physical field plane and the half-row selector
    // already occupy their final positions shifted right by one.
    const U offset = (word&0x00ffe008u)<<1;
    return {work+offset,roots+((word>>4)&15u),word&3u};
}

OCTET_INLINE int carry_tile(U word) {
    return int(word>>24); // 255 is idle
}

OCTET_INLINE int first_row(int block) {
    return (block-8)*warps;
}

#if defined(__CUDACC__) || defined(__CUDA__)
template<bool Inverse>
OCTET_INLINE void column(Column job, S* shared, int lane) {
    using folded_transform::detail::column_phase;
    const S q = job.bank->first[0].value;
    column_phase<true,Inverse,false>(job.address,job.address,job.bank,q,shared,lane);
    asm volatile("barrier.sync 1, 512;" ::: "memory");
    column_phase<false,Inverse,false>(job.address,job.address,job.bank,q,shared,lane);
}

template<int A>
__global__ void __launch_bounds__(block_threads,1) pipeline(
        U* work, const Bank* roots, const uint16_t* draws, const uint8_t* parity, uint8_t* next) {
    static_assert(A==1 || A==3);
    extern __shared__ Storage storage[];
    const auto grid = cooperative_groups::this_grid();
    const int id = blockIdx.x;
    const int lane = threadIdx.x;
    S edge_slope = 0;
    #pragma unroll 1
    for (int epoch=0; epoch<epochs; ++epoch) {
        if (epoch) grid.sync();
        const U word = dispatch_words[0][id][epoch];
        if (lane<threads) {
            const auto job = decode(word,work,roots);
            if (job.action==1) column<false>(job,storage[0].column,lane);
            if (job.action==2) column<true>(job,storage[0].column,lane);
        } else {
            const int t = carry_tile(word);
            if (t<tiles) {
                Storage& a = storage[1];
                const int first = first_row(id);
                if (!t) {
                    initialize<A>(work,draws,a.carry,first,edge_slope,parity);
                }
                advance<A>(work,draws,a.carry,first,t,edge_slope,parity,next);
            }
        }
    }
}
#endif
#undef OCTET_INLINE
} // namespace folded_ring

namespace resident {
using namespace folded_ring;

#if defined(__CUDACC__) || defined(__CUDA__)
#define OCTET_INLINE __device__ __forceinline__
#endif



using folded_transform::Compact;
struct Staged {
    S column[8192];
    CarryStorage carry;
    Compact banks[2];
};
static_assert(offsetof(Staged,carry)==32768 && offsetof(Staged,banks)==45504);
static_assert(sizeof(Staged)==54240 && sizeof(Staged)<=shared_bytes);

struct Column {
    U* address;
    const Compact* bank;
    U action; // zero idle, one forward, two inverse
};

OCTET_INLINE Column decode(U word, U* work, const Compact* roots) {
    // The 11-bit physical field plane and the half-row selector
    // already occupy their final positions shifted right by one.
    const U offset = (word&0x00ffe008u)<<1;
    return {work+offset,roots+((word>>2)&1u),word&3u};
}

OCTET_INLINE int carry_tile(U word) {
    return int(word>>24); // 255 is idle
}

OCTET_INLINE int first_row(int block) {
    return (block-8)*warps;
}

#if defined(__CUDACC__) || defined(__CUDA__)
template<bool Inverse>
OCTET_INLINE void column(Column job, S* shared, int lane) {
    using folded_transform::detail::column_phase;
    const S q = job.bank->first[0].value;
    column_phase<true,Inverse,false>(job.address,job.address,job.bank,q,shared,lane);
    asm volatile("barrier.sync 1, 512;" ::: "memory");
    column_phase<false,Inverse,false>(job.address,job.address,job.bank,q,shared,lane);
}

template<int A>
__global__ void __launch_bounds__(block_threads,1) pipeline(
        U* work, const Bank* roots, const uint16_t* draws, const uint8_t* parity, uint8_t* next) {
    static_assert(A==1 || A==3);
    extern __shared__ Staged staged[];
    const auto grid = cooperative_groups::this_grid();
    const int id = blockIdx.x;
    const int lane = threadIdx.x;

    if (lane<640) {
        const U tag = dispatch_words[1][id][epochs];
        const int slot = lane/320;
        const U field = (tag>>(4*slot))&15u;
        if (field!=15)
            folded_transform::copy_vector(staged[0].banks[slot],roots[field],lane-slot*320);
    }
    __syncthreads();
    S edge_slope = 0;
    #pragma unroll 1
    for (int epoch=0; epoch<epochs; ++epoch) {
        if (epoch) grid.sync();
        const U word = dispatch_words[1][id][epoch];
        if (lane<threads) {
            const auto job = decode(word,work,staged[0].banks);
            if (job.action==1) column<false>(job,staged[0].column,lane);
            if (job.action==2) column<true>(job,staged[0].column,lane);
        } else {
            const int t = carry_tile(word);
            if (t<tiles) {
                Staged& a = staged[0];
                const int first = first_row(id);
                if (!t) {
                    initialize<A>(work,draws,a.carry,first,edge_slope,parity);
                }
                advance<A>(work,draws,a.carry,first,t,edge_slope,parity,next);
            }
        }
    }
}
#endif
#undef OCTET_INLINE
} // namespace folded_ring
