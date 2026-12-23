// Included after the generated tile-major signed carry helpers.
#pragma once
namespace ring {
constexpr int epochs = 146;
constexpr int words_per_block = 152;
constexpr int block_threads = 2*threads;
constexpr int shared_bytes = 2*sizeof(Storage);
static_assert(blocks==40 && block_threads==1024 && shared_bytes==65536);
static_assert(sizeof(Bank)==2831232 && sizeof(CarryStorage)==25856);
static_assert(fields==11 && width==32 && plane==16384 && tiles==128);

#if defined(__CUDACC__) || defined(__CUDA__)
#define OCTET_INLINE __device__ __forceinline__
alignas(32) static __constant__ U dispatch_words[blocks][words_per_block] =
#else
#define OCTET_INLINE inline
alignas(32) static constexpr U dispatch_words[blocks][words_per_block] =
#endif
#include "gfn_aligned_octet_dispatch.inc"
;
static_assert(sizeof(dispatch_words)==24320);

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
    using pair_transform::detail::column_phase;
    const S q = job.bank->first[0].value;
    column_phase<true,Inverse,false>(job.address,job.address,job.bank,q,shared,lane);
    asm volatile("barrier.sync 1, 512;" ::: "memory");
    column_phase<false,Inverse,false>(job.address,job.address,job.bank,q,shared,lane);
}

template<int A>
__global__ void __launch_bounds__(block_threads,1) pipeline(
        U* work, const Bank* roots, const uint16_t* draws) {
    static_assert(A==1 || A==3);
    extern __shared__ Storage storage[];
    const auto grid = cooperative_groups::this_grid();
    const int id = blockIdx.x;
    const int lane = threadIdx.x;
    S edge_slope = 0;
    S saved[5] = {};
    #pragma unroll 1
    for (int epoch=0; epoch<epochs; ++epoch) {
        if (epoch) grid.sync();
        const U word = dispatch_words[id][epoch];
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
                    initialize<A>(work,draws,a.carry,first);
                    seed_registers(a.carry,edge_slope,saved);
                }
                advance<A>(work,draws,a.carry,first,t,edge_slope,saved);
            }
        }
    }
}
#endif
#undef OCTET_INLINE
} // namespace ring
