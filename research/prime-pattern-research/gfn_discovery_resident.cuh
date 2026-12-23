// An eight-column boundary for the 512 x 4096 parity square.
#pragma once
#include <gfn_pair_transform.cuh>
#include <gfn_discovery_direct_carry.cuh>
#if defined(__CUDA__) || defined(__CUDACC__)
#include <cooperative_groups.h>
#define STRIP_INLINE __device__ __forceinline__
#else
#define STRIP_INLINE inline
#endif

namespace resident {
using direct::S;
using direct::U;
using pair_transform::Bank;
namespace tr = pair_transform::detail;
using tr::ColumnWords;
constexpr int rows = 512, pitch = 4096, n = rows*pitch, fields = 11;
constexpr int blocks = 40, plane = rows*32, shared_words = 4*rows*8;
static_assert(n == pair_transform::size && fields == pair_transform::fields);
// The original all-register experiment uses zero. Two fields at a
// time may instead reuse their own slots in the tiled work image.
constexpr int staged_fields = 4;
static_assert(staged_fields==0 || staged_fields==2 || staged_fields==4);

STRIP_INLINE int begin(int block) {
    return block*96 + 8*(block < 32 ? block : 32);
}

STRIP_INLINE int image_offset(int column, int field) {
    return (column/32*fields + field)*plane + column%32;
}

// Present a subset of the original 16-column logical lanes. The partner
// bit stays at 16 even in the 64-thread two-column prelude.
template<int Width>
STRIP_INLINE int logical(int thread) {
    static_assert(Width == 8 || Width == 2);
    const int row = ((thread>>4)&1) + 2*((thread&15)/Width) + (thread/32)*(32/Width);
    return row*16 + thread%Width;
}

// Linear over XOR, so the register offset can be applied independently.
template<int Width, int Stride>
STRIP_INLINE int transpose(int lane, int digit) {
    const int raw = (16*(lane/Stride)+digit)*Stride + lane%Stride;
    const int row = raw/16;
    const int skew = (row>>4) ^ (row>>8);
    return ((row ^ (skew & (32/Width-1)))*Width) + raw%16;
}

template<int Width>
STRIP_INLINE int slot(int row, int column) {
    const int skew = (column&1) | ((column&6)<<1);
    return (row/32)*(32*Width) + column*32 + ((row&31)^skew);
}

// Generated from the same unrolled skipped column body as the reference.
#include "resident_phase.inc"

// Four lanes share one sector. For a fixed strip, the address decodes
// uniquely into a pair, a column, a row and a member of the pair.
STRIP_INLINE int pair_offset(int first, int field, int row, int col) {
    const int line = (col%4)*(rows/4)+row/4;
    return image_offset(first,field+col/4)+32*line+2*(row%4);
}

template<int First, bool Read>
STRIP_INLINE void transfer(U* work, int first, int row, int col, U* words) {
    U* offset = work+pair_offset(first,First,row,col);
    auto* pair = __builtin_assume_aligned(reinterpret_cast<uint8_t*>(offset),8);
    if constexpr (Read) __builtin_memcpy(words,pair,8);
    else __builtin_memcpy(pair,words,8);
}

#if defined(__CUDA__) || defined(__CUDACC__)
// An identity shuffle at each use lets the compiler build fresh addresses
// instead of keeping the transpose offsets live across the entire loop.
STRIP_INLINE int fresh_lane() {
    return int(__shfl_xor_sync(0xffffffffu,unsigned(threadIdx.x),0));
}
#endif

struct Edge {
    S sent[6], slope;
};

struct Local {
    U digit[8][8-staged_fields];
};

STRIP_INLINE int shared_field(int field) {
    return field == 10 ? 4096 : 8192 + (field-8)*4096;
}

STRIP_INLINE int seed_field(int field) {
    return field < 8 ? 8192 + field*1024 : 4096 + (field-8)*1024;
}

template<int A>
STRIP_INLINE Edge bootstrap(const S* data, int first, int row,
                            const uint16_t* draws, const uint8_t* parity) {
    const int start = (row*pitch + first - 2) & (n-1);
    direct::First pair[2];
    #pragma unroll
    for (int col=0; col<2; ++col) {
        U words[fields];
        #pragma unroll
        for (int j=0; j<fields; ++j)
            words[j] = U(data[seed_field(j) + slot<2>(start/pitch,col)]);
        pair[col] = direct::recover<A>(words,1,parity,start+col);
    }
    Edge edge;
    edge.slope = direct::project<A>(pair[1],pair[0].sent,draws[start+1]).h;
    const bool wrap = !row && !first;
    if (wrap) edge.slope = -edge.slope;
    #pragma unroll
    for (int j=0; j<6; ++j) edge.sent[j] = wrap ? -pair[1].sent[j] : pair[1].sent[j];
    return edge;
}

template<int First, bool Gather>
STRIP_INLINE void exchange_fields(Local& local, S* data, int row, U* work, int first) {
    if constexpr (First<staged_fields) {
        #pragma unroll
        for (int col=0; col<8; ++col) {
            U words[2];
            const int k = 8192+slot<8>(row,col);
            if constexpr (Gather) {
                words[0] = U(data[k]);
                words[1] = U(data[k+4096]);
            }
            transfer<First,!Gather>(work,first,row,col,words);
            if constexpr (!Gather) {
                data[k] = S(words[0]);
                data[k+4096] = S(words[1]);
            }
        }
    } else {
        #pragma unroll
        for (int j=0; j<2; ++j) {
            #pragma unroll
            for (int col=0; col<8; ++col) {
                S& cell = data[8192+j*4096+slot<8>(row,col)];
                U& reg = local.digit[col][First-staged_fields+j];
                if constexpr (Gather) reg = U(cell);
                else cell = S(reg);
            }
        }
    }
}

template<int A>
STRIP_INLINE void carry(U* work, Local& local, Edge& edge, S* data, int row, int first,
                        const uint16_t* draws, const uint8_t* parity, uint8_t* next) {
    const int start = row*pitch+first;
    // Eight consecutive positions need four bytes of diagonal parity per half.
    U left, right;
    __builtin_memcpy(&left, __builtin_assume_aligned(parity+start/2,4), 4);
    __builtin_memcpy(&right, __builtin_assume_aligned(parity+start/2+n/2,4), 4);
    alignas(16) uint16_t draw[8];
    alignas(8) uint8_t bits[8];
    __builtin_memcpy(draw, __builtin_assume_aligned(draws+start,16), 16);
    #pragma unroll
    for (int col=0; col<8; ++col) {
        U words[fields];
        if constexpr (staged_fields>=2) transfer<0,true>(work,first,row,col,words);
        if constexpr (staged_fields>=4) transfer<2,true>(work,first,row,col,words+2);
        #pragma unroll
        for (int j=staged_fields; j<8; ++j) words[j] = local.digit[col][j-staged_fields];
        #pragma unroll
        for (int j=8; j<fields; ++j) words[j] = U(data[shared_field(j)+slot<8>(row,col)]);
        const U diagonal = (col&1) ? 0 : ((left^right)>>(4*col))&1;
        const auto x = direct::resident_recover<A>(words,1,diagonal);
        auto y = direct::project<A>(x,edge.sent,draw[col]);
        bits[col] = direct::emit<A>(y,edge.slope,words,1);
        edge.slope = y.h;
        #pragma unroll
        for (int j=0; j<6; ++j) edge.sent[j] = x.sent[j];
        if constexpr (staged_fields>=2) transfer<0,false>(work,first,row,col,words);
        if constexpr (staged_fields>=4) transfer<2,false>(work,first,row,col,words+2);
        #pragma unroll
        for (int j=staged_fields; j<8; ++j) local.digit[col][j-staged_fields] = words[j];
        #pragma unroll
        for (int j=8; j<fields; ++j) data[shared_field(j)+slot<8>(row,col)] = S(words[j]);
    }
    __builtin_memcpy(__builtin_assume_aligned(next+start,8), bits, 8);
}

// A batch uses separate transpose and row storage. The two half-waves
// always end with a block barrier, including any inactive warps.
struct Block {
    U* image;
    const Bank* roots;
    S* data;

    template<int Width, int First, int Count, int Offset, bool Inverse>
    STRIP_INLINE void batch(int column) {
        constexpr int size = rows*Width;
        constexpr int lanes = size/16;
        constexpr int active = Count*lanes;
        static_assert(First+Count <= fields && active <= rows);
        static_assert(Count*size <= Offset && Offset+Count*size <= shared_words);
#if defined(__CUDA__) || defined(__CUDACC__)
        const int id = Width==8 ? fresh_lane() : int(threadIdx.x);
        const int group = id/lanes;
        const int field = First+group;
        const int lane = logical<Width>(id%lanes);
        if (id < active)
            phase<Width,true,Inverse>(image+image_offset(column,field),data+Offset+group*size,
                                      roots+field,data+group*size,lane);
        __syncthreads();
        if (id < active)
            phase<Width,false,Inverse>(image+image_offset(column,field),data+Offset+group*size,
                                       roots+field,data+group*size,lane);
        __syncthreads();
#else
        for (int group=0; group<Count; ++group) {
            const int field = First+group;
            tr::ColumnWords sent[512];
            auto half = [&](auto before) {
                for (int capture=int(bool(before)!=Inverse); capture>=0; --capture)
                    for (int id=lanes-1; id>=0; --id)
                        phase<Width,decltype(before)::value,Inverse>(
                            image+image_offset(column,field),data+Offset+group*size,
                            roots+field,data+group*size,logical<Width>(id),sent,capture);
            };
            half(std::true_type{});
            half(std::false_type{});
        }
#endif
    }

    STRIP_INLINE void seed(int first) {
        const int previous = (first-2)&(pitch-1);
        batch<2,0,8,8192,true>(previous);
        batch<2,8,3,4096,true>(previous);
    }

    template<int First, bool Inverse>
    STRIP_INLINE void pair(int first, Local* local) {
        if constexpr (Inverse) batch<8,First,2,8192,true>(first);
#if defined(__CUDA__) || defined(__CUDACC__)
        exchange_fields<First,Inverse>(*local,data,fresh_lane(),image,first);
        if constexpr (!Inverse) __syncthreads();
#else
        for (int row=0; row<rows; ++row)
            exchange_fields<First,Inverse>(local[row],data,row,image,first);
#endif
        if constexpr (!Inverse) batch<8,First,2,8192,false>(first);
    }

    STRIP_INLINE void inverse(int first, Local* local) {
        pair<0,true>(first,local);
        pair<2,true>(first,local);
        pair<4,true>(first,local);
        pair<6,true>(first,local);
        batch<8,8,2,8192,true>(first);
        batch<8,10,1,4096,true>(first);
    }

    STRIP_INLINE void forward(int first, Local* local) {
        batch<8,10,1,4096,false>(first);
        batch<8,8,2,8192,false>(first);
        pair<6,false>(first,local);
        pair<4,false>(first,local);
        pair<2,false>(first,local);
        pair<0,false>(first,local);
    }
};

#if defined(__CUDA__) || defined(__CUDACC__)
template<int A>
__global__ void __launch_bounds__(rows,1) pipeline(
        U* work, const Bank* roots, const uint16_t* draws, const uint8_t* parity, uint8_t* next) {
    extern __shared__ S shared[];
    Block block{work,roots,shared};
    const int row = threadIdx.x;
    const int start = begin(blockIdx.x);
    const int stop = begin(blockIdx.x+1);
    block.seed(start);
    auto edge = bootstrap<A>(shared,start,row,draws,parity);
    cooperative_groups::this_grid().sync();
    #pragma unroll 1
    for (int col=start; col<stop; col+=8) {
        Local local;
        block.inverse(col,&local);
        carry<A>(work,local,edge,shared,fresh_lane(),col,draws,parity,next);
        __syncthreads();
        block.forward(col,&local);
    }
}
#endif
} // namespace resident
#undef STRIP_INLINE
