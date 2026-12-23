// Seven exterior levels of the signed 128 x 16384 transform.
#pragma once
#include <gfn_pair_transform.cuh>
#include <gfn_discovery_direct_carry.cuh>
#include <cooperative_groups.h>

namespace local_exterior {
using direct::S;
using direct::U;
using oriented::Root;
namespace tr = pair_transform::detail;
constexpr int rows = 128, columns_per_row = 16384, fields = 11;
constexpr int length = rows*columns_per_row, group = rows*8;
constexpr int blocks = 40, threads = 1024, root_count = fields*rows;
static_assert(length == pair_transform::size && fields == pair_transform::fields);

struct Storage {
    U data[fields*group];
    S edge[7][rows];
    Root roots[root_count];
};
constexpr int shared_bytes = sizeof(Storage);
static_assert(shared_bytes == 59904);

#define EXTERIOR_INLINE __device__ __forceinline__

// Two neighboring fields share a line of 16 roots. The last field uses
// eight-root lines. Component order reverses on the upper half of a layer
// so that a reflected prefix selects the same bank within its field.
struct Table {
    const Root* base;
    int stride;

    EXTERIOR_INLINE Table(const Root* packed, int field)
        : base(packed + 256*(field/2) + 8*(field%2)), stride(field == 10 ? 8 : 16) {}

    template<bool Back, int Depth>
    EXTERIOR_INLINE Root weight(int prefix) const {
        constexpr int span = 1 << Depth;
        const bool reflect = Depth && (Back ? !(prefix&1) : (prefix&2) != 0);
        const int node = reflect ? span-1-prefix : prefix;
        int line, component;
        if constexpr (Depth < 4) {
            line = (span+node)/8;
            component = (span+node)%8;
        } else {
            constexpr int children = span/16;
            const int half = node/(8*children);
            line = 2*children + 2*(node%children) + half;
            component = (node/children%8) ^ (7*half);
        }
        const Root w = base[line*stride+component];
        if constexpr (Depth%4 == 1 || Depth%4 == 2) {
            if (reflect) return {-w.value,-w.quotient};
        }
        return w;
    }
};

template<bool Back, int Depth>
EXTERIOR_INLINE void butterfly(S& a, S& b, S q, Root w, int prefix) {
    constexpr bool direct_node = Depth%4 == 1 || Depth%4 == 2;
    constexpr bool odd = Depth%2 != 0;
    if constexpr (Back) {
        // The inverse scratch write already exchanges the depth-four arms.
        const bool swap = Depth != 4 && (prefix&1);
        const bool direct = direct_node || (Depth == 4 && (prefix&1));
        tr::join<Depth == 0>(a,b,w,q,-q,swap,direct,odd,odd);
    } else if constexpr (Depth == 4) {
        // Apply the sign after rounding to preserve exact half ties.
        const U sign = 1u-U(prefix&2);
        const U plain = U(a);
        const U term = U(oriented::times(b,w,q));
        a = S(plain+sign*term);
        b = S(sign*plain-term);
    } else {
        if constexpr (Depth == 2 || Depth == 6) {
            if (prefix&2) {
                const S tmp = a;
                a = b;
                b = tmp;
            }
        }
        tr::split(a,b,w,q,-q,!direct_node && (prefix&2),!odd);
    }
}

template<bool Back, int First, int Count, int Pass=0>
EXTERIOR_INLINE void levels(S* x, const Table& table, int prefix) {
    constexpr int layer = Back ? Count-1-Pass : Pass;
    constexpr int half = 1 << (Count-1-layer);
    constexpr int depth = First+layer;
    const S q = table.base[0].value;
    #pragma unroll
    for (int child=0; child<(1<<layer); ++child) {
        const int p = (prefix<<layer)+child;
        const Root w = table.weight<Back,depth>(p);
        S* v = x + 2*half*child;
        #pragma unroll
        for (int i=0; i<half; ++i) butterfly<Back,depth>(v[i],v[i+half],q,w,p);
    }
    if constexpr (Pass+1 < Count) levels<Back,First,Count,Pass+1>(x,table,prefix);
}

EXTERIOR_INLINE int offset(int field, int prefix, int col) {
    const int change = ((col>>3)^(col>>10))&3;
    const int physical = col^(change<<3)^(change<<10);
    return ((physical/32*fields+field)*rows+prefix)*32+physical%32;
}

EXTERIOR_INLINE int edge_slot(int row) {
    return row^((row>>5)<<2);
}

template<int Width>
EXTERIOR_INLINE int handoff(int field, int row, int col) {
    if constexpr (Width == 8) return field*group + 8*(row^(row>>5)) + col;
    return 3072 + 512*(field/2) + 32*(row/8) + 2*((edge_slot(row)&15)^(8*(field&1))) + col;
}

template<int Width>
EXTERIOR_INLINE int scratch(int field, int prefix, int residue, int col) {
    if constexpr (Width == 8) return field*group + 64*prefix + 8*(residue^(prefix&3)) + col;
    return 512*(field/2) + 32*prefix + 16*(field&1) + 2*(residue^(prefix&7)) + col;
}

// Each thread holds two eight-word prefixes. Standalone blocks own just
// one field, so their scratch origin is always zero.
template<bool Back, int Width, bool Standalone=false>
EXTERIOR_INLINE void three(U* dst, const U* src, const Root* roots,
                           int field, int lane, int first) {
    const Table table(roots,field);
    const int col = lane%Width;
    #pragma unroll
    for (int high=0; high<2; ++high) {
        const int p = lane/Width + 8*high;
        const int mask = Back ? 4*(p&1) : 2*(p&3);
        const int base = offset(field,8*p,first+col);
        S x[8];
        #pragma unroll
        for (int j=0; j<8; ++j) {
            const int slot = scratch<Width>(Standalone ? 0 : field,p,j^mask,col);
            x[j] = S(src[Back ? base+32*j : slot]);
        }
        levels<Back,4,3>(x,table,p);
        #pragma unroll
        for (int j=0; j<8; ++j) {
            const int slot = scratch<Width>(Standalone ? 0 : field,p,j^mask,col);
            dst[Back ? slot : base+32*j] = U(x[j]);
        }
    }
}

template<bool Back, int Width, bool Standalone>
EXTERIOR_INLINE int exterior_word(int field, int row, int col, int first) {
    if constexpr (!Standalone) return handoff<Width>(field,row,col);
    const int i = row*columns_per_row + first + col;
    if constexpr (!Back) return field*length+i;
    // Match direct_exit::Layout<>::source(i) and its original field stride.
    return ((i%4096)/32*fields+field)*16384 + (i/4096)*32 + i%32;
}

template<bool Back, int Width, bool Standalone=false>
EXTERIOR_INLINE void four(U* dst, const U* src, const Root* roots,
                          int field, int lane, int first) {
    const int a = lane/Width, col = lane%Width;
    S x[16];
    #pragma unroll
    for (int i=0; i<16; ++i) {
        const int slot = scratch<Width>(Standalone ? 0 : field,i,a,col);
        const int word = exterior_word<Back,Width,Standalone>(field,8*i+a,col,first);
        x[i] = S(src[Back ? slot : word]);
    }
    // Aliases between scratch and handoff change only the two low bits
    // of a. The warp owns all of them. The two-column areas are disjoint.
    if constexpr (!Standalone && Width == 8) __syncwarp(0xffffffffu);
    levels<Back,0,4>(x,Table(roots,field),0);
    #pragma unroll
    for (int i=0; i<16; ++i) {
        const int slot = scratch<Width>(Standalone ? 0 : field,i,a,col);
        const int word = exterior_word<Back,Width,Standalone>(field,8*i+a,col,first);
        dst[Back ? word : slot] = U(x[i]);
    }
}

EXTERIOR_INLINE int side(int index) {
    const int row = index/columns_per_row, col = index%columns_per_row;
    return (col/8)*group + 32*(row%32) + 16*(row/32%2) + 2*(col%8) + row/64;
}

EXTERIOR_INLINE U diagonal(const uint8_t* old, int index) {
    if (index&1) return 0;
    // side(index/2) and side(index/2 + length/2) are an aligned byte pair.
    uint16_t pair;
    __builtin_memcpy(&pair,__builtin_assume_aligned(old+side(index/2),2),2);
    return U((pair^(pair>>8))&1);
}

template<int A>
EXTERIOR_INLINE void bootstrap(Storage& state, int first, const uint16_t* draws,
                               const uint8_t* old) {
    const int lane = threadIdx.x;
    const int row = 4*(lane/32) + (lane/2)%4 + 32*((lane/8)%4);
    const int col = lane&1;
    const int index = (row*columns_per_row + first - 2 + col)&(length-1);
    U words[fields];
    #pragma unroll
    for (int f=0; f<fields; ++f)
        words[f] = state.data[handoff<2>(f,index/columns_per_row,col)];
    const auto x = direct::resident_recover<A>(words,1,diagonal(old,index));
    S previous[6];
    #pragma unroll
    for (int j=0; j<6; ++j) previous[j] = S(__shfl_xor_sync(0xffffffffu,U(x.sent[j]),1));
    if (col) {
        const auto h = direct::project<A>(x,previous,draws[side(index)]).h;
        // The final two digits precede the wrap. Apply its sign only now.
        const bool wrap = index == length-1;
        const int k = edge_slot(row);
        #pragma unroll
        for (int j=0; j<6; ++j) state.edge[j][k] = wrap ? -x.sent[j] : x.sent[j];
        state.edge[6][k] = wrap ? -h : h;
    }
}

EXTERIOR_INLINE S predecessor(S word, S& saved, int lane) {
    S send = word;
    if ((lane&7) == 7) {
        send = saved;
        saved = word;
    }
    return __shfl_sync(0xffffffffu,send,(lane&24)|((lane+7)&7));
}

template<int A>
EXTERIOR_INLINE void advance(Storage& state, int first, const uint16_t* draws,
                             const uint8_t* old, uint8_t* next) {
    const int lane = threadIdx.x;
    const int row = lane/32 + 32*((lane/8)%4);
    const int col = lane%8;
    const int index = row*columns_per_row + first + col;
    U* current = state.data + handoff<8>(0,row,col);
    const auto x = direct::resident_recover<A>(current,group,diagonal(old,index));
    S previous[6];
    const int k = edge_slot(row);
    #pragma unroll
    for (int j=0; j<6; ++j)
        previous[j] = predecessor(x.sent[j],state.edge[j][k],lane);
    const int slot = side(index);
    auto y = direct::project<A>(x,previous,draws[slot]);
    const S h = predecessor(y.h,state.edge[6][k],lane);
    next[slot] = direct::emit<A>(y,h,current,group);
}

EXTERIOR_INLINE int begin_strip(int id) {
    return 8*(51*id + (id < 8 ? id : 8));
}

// Launch cooperatively on 40 blocks with shared_bytes dynamic shared memory.
// The root table is packed as in gfn_family_local128_cost.py, including q at
// node zero. The two parity buffers are disjoint and use the same view as draws.
template<int A>
__global__ void __launch_bounds__(1024,1) pipeline(
        unsigned* work, const Root* packed, const uint16_t* draws,
        const uint8_t* old, uint8_t* next) {
    static_assert(A == 1 || A == 3);
    extern __shared__ Storage shared[];
    Storage& state = shared[0];
    const int lane = threadIdx.x;
    state.roots[lane] = packed[lane];
    if (lane + threads < root_count) state.roots[lane+threads] = packed[lane+threads];
    __syncthreads();

    const int start = begin_strip(blockIdx.x);
    const int stop = begin_strip(blockIdx.x+1);
    const int prior = (start-2)&(columns_per_row-1);
    if (lane < 16*fields)
        three<true,2>(state.data,work,state.roots,lane/16,lane%16,prior);
    if (lane < 192) __syncwarp(0xffffffffu);
    if (lane < 16*fields)
        four<true,2>(state.data,state.data,state.roots,lane/16,lane%16,prior);
    __syncthreads();
    if (lane < 2*rows) bootstrap<A>(state,start,draws,old);
    cooperative_groups::this_grid().sync();

    #pragma unroll 1
    for (int first=start; first<stop; first+=8) {
        if (lane < 64*fields)
            three<true,8>(state.data,work,state.roots,lane/64,lane%64,first);
        __syncthreads();
        if (lane < 64*fields)
            four<true,8>(state.data,state.data,state.roots,lane/64,lane%64,first);
        __syncthreads();
        advance<A>(state,first,draws,old,next);
        __syncthreads();
        if (lane < 64*fields)
            four<false,8>(state.data,state.data,state.roots,lane/64,lane%64,first);
        __syncthreads();
        // The next inverse overwrites only this thread's own scratch words.
        if (lane < 64*fields)
            three<false,8>(work,state.data,state.roots,lane/64,lane%64,first);
    }
}

// Standalone input or output. Grid (2048,11), 64 threads, disjoint images.
template<bool Back>
__global__ void __launch_bounds__(64) columns(unsigned* dst, const unsigned* src, const Root* packed) {
    __shared__ U data[group];
    const int field = blockIdx.y, lane = threadIdx.x, first = 8*blockIdx.x;
    if constexpr (Back) three<true,8,true>(data,src,packed,field,lane,first);
    else four<false,8,true>(data,src,packed,field,lane,first);
    __syncthreads();
    if constexpr (Back) four<true,8,true>(dst,data,packed,field,lane,first);
    else three<false,8,true>(dst,data,packed,field,lane,first);
}

// Grid (512,32), 128 threads. Conversion requires distinct buffers.
template<bool Unpack, class T>
__global__ void __launch_bounds__(128) convert(T* dst, const T* src) {
    static_assert(sizeof(T) == 1 || sizeof(T) == 2);
    __shared__ U tile[128];
    const int warp = threadIdx.x/32, lane = threadIdx.x%32;
    const int first = blockIdx.x*32, row = blockIdx.y;
    const int g = lane/8, col = 8*warp + lane%8;
    const int ordinary = (row+32*warp)*columns_per_row + first + lane;
    const int packed = side((row+32*g)*columns_per_row + first + col);
    const int a = 32*warp + (lane^(8*warp));
    const int b = 32*g + (col^(8*g));
    tile[Unpack ? b : a] = src[Unpack ? packed : ordinary];
    __syncthreads();
    dst[Unpack ? ordinary : packed] = T(tile[Unpack ? a : b]);
}

#undef EXTERIOR_INLINE
} // namespace local_exterior
