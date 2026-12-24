#pragma once
#include "gfn_discovery_trit_octet.cuh"

#if defined(__CUDACC__)
#define CUBE_STEP __device__ __forceinline__
#else
#define CUBE_STEP inline
#endif

namespace trit_wings {
using trit_octet::S;
using trit_octet::I;
using trit_octet::U;
constexpr int fields = 17, n = 1 << 21, leaves = n/8;
constexpr int plane = 512*32, deep = leaves/2;
constexpr int middle_roots = deep-512;

struct alignas(8) Root {
    S value, quotient;
};
struct alignas(16) Pair {
    Root plain, weighted;
};
struct alignas(16) Column {
    Root f[512], b[512];
    Root modified[16][8];
    Pair scale[8];
};
struct alignas(16) Tail {
    Root f, b;
    S twist, positive, negative, pad;
};
struct Bank {
    Root f[middle_roots], b[middle_roots];
    Tail last[deep];
};
static_assert(sizeof(Column) == 9344 && sizeof(Tail) == 32);
static_assert(32768 + 12672 + 2*sizeof(Column) <= 65536);

CUBE_STEP S times(S x, Root root, S q) {
    const S multiple = S((I(x)*root.quotient + (I(1)<<31)) >> 32);
    return S(U(x)*U(root.value) - U(multiple)*U(q));
}

// A one bit selects a centered plain fold. Character zero is the root.
// The final inverse has two scaled outputs and needs no plain fold.
template<int Shift, bool Inverse>
CUBE_STEP
constexpr unsigned mask() {
    if constexpr (Shift == 28)
        return Inverse ? 0b010010001000100001u : 0b000000000010000000u;
    if constexpr (Shift == 29)
        return Inverse ? 0b001010100100101001u : 0b000010001000100010u;
    return Inverse ? 0b011110111011101111u : 0b010110101101011010u;
}

template<int Shift, int Depth, bool Inverse>
CUBE_STEP S plain(S x, S q) {
    if constexpr ((mask<Shift, Inverse>() >> (17-Depth)) & 1u)
        return trit_octet::fold<Shift>(x, q);
    return x;
}

template<int Shift, int Depth>
CUBE_STEP void split(S& a, S& b, Root w, S q, bool reverse) {
    const S x = plain<Shift, Depth, false>(reverse ? b : a, q);
    const S y = times(reverse ? a : b, w, q);
    a = x+y;
    b = x-y;
}

template<int Shift, int Depth>
CUBE_STEP void join(S& a, S& b, Root w, S q, bool swap) {
    const S x = plain<Shift, Depth, true>(a+b, q);
    const S y = times(a-b, w, q);
    a = swap ? y : x;
    b = swap ? x : y;
}

// Each run has four layers. The first two inverse orientation bits and
// second forward bit are handled by permuting addresses at the run edge.
template<int Shift, int Start, int Local, bool Inverse, bool Prefix>
CUBE_STEP void layer(S* x, const Root* roots, int group, S q,
                     const Column* column, int degree) {
    constexpr int depth = Start+Local;
    constexpr int half = 8 >> Local;
    constexpr int offset = Start < 9 ? 0 : 512;
    #pragma unroll
    for (int g = 0; g < (1<<Local); ++g) {
        const int slot = (1<<depth) - offset + (g<<Start) + group;
        const Root root = roots[slot];
        const bool reverse = Start > 1 && Local == 3 && (g & 2);
        const bool swap = Start > 1 && ((Local == 2 && (g & 1)) || reverse);
        #pragma unroll
        for (int i = 0; i < half; ++i) {
            const int j = 2*g*half+i;
            if constexpr (Inverse) {
                join<Shift, depth>(x[j], x[j+half], root, q, swap);
            } else {
                Root w = root;
                if constexpr (Prefix && Start == 1 && Local < 3) {
                    if (i < 2) w = column->modified[(1<<depth)+2*g+group][degree];
                }
                split<Shift, depth>(x[j], x[j+half], w, q, reverse);
            }
        }
    }
}

template<int Shift, int Start, bool Inverse, bool Prefix=false>
CUBE_STEP void run(S* x, const Root* roots, int group, S q,
                   const Column* column=nullptr, int degree=0) {
    layer<Shift, Start, Inverse ? 3 : 0, Inverse, Prefix>(x, roots, group, q, column, degree);
    layer<Shift, Start, Inverse ? 2 : 1, Inverse, Prefix>(x, roots, group, q, column, degree);
    layer<Shift, Start, Inverse ? 1 : 2, Inverse, Prefix>(x, roots, group, q, column, degree);
    layer<Shift, Start, Inverse ? 0 : 3, Inverse, Prefix>(x, roots, group, q, column, degree);
}

CUBE_STEP int forward_mask(int group) { return (group & 1)*4; }
CUBE_STEP int inverse_mask(int group) { return (group & 1)*12; }

template<int Shift, bool Prefix>
CUBE_STEP void entry(S* x, const Column& col, S q, int degree) {
    if constexpr (Prefix) x[0] = times(x[0], col.modified[0][degree], q);
    #pragma unroll
    for (int i = 0; i < 8; ++i) {
        const auto root = Prefix && i == 0 ? col.modified[1][degree] : col.f[1];
        split<Shift, 0>(x[i], x[i+8], root, q, false);
    }
}

CUBE_STEP void output(S* x, const Column& col, S q, int degree) {
    const Pair w = col.scale[degree];
    #pragma unroll
    for (int i = 0; i < 8; ++i) {
        const S a = x[i], b = x[i+8];
        x[i] = times(a+b, w.plain, q);
        x[i+8] = times(a-b, w.weighted, q);
    }
}

// Swap row bit 4 with the highest branch bit in each warp.
template<bool Inverse>
CUBE_STEP void exchange(S* y, const S* x, int upper
#if !defined(__CUDACC__)
                        , const S* partner
#endif
) {
    #pragma unroll
    for (int i = 0; i < 8; ++i) {
        const int a = Inverse ? 2*i : i;
        const int b = Inverse ? 2*i+1 : i+8;
#if defined(__CUDACC__)
        const S peer = __shfl_xor_sync(0xffffffffu, upper ? x[a] : x[b], 16);
#else
        const S peer = upper ? partner[b] : partner[a];
#endif
        const int lo = Inverse ? i : 2*i;
        const int hi = Inverse ? i+8 : 2*i+1;
        y[lo] = upper ? peer : x[a];
        y[hi] = upper ? x[b] : peer;
    }
}

CUBE_STEP int column_slot(int logical) {
    return logical ^ (logical >> 4) ^ ((logical >> 8) & 16);
}

template<bool Before, bool Inverse>
CUBE_STEP void transpose(S* x, S* scratch, int lane) {
    const int h = (lane >> 4) & 1;
    const int group = lane >> 4;
    const int mask = Inverse ? inverse_mask(group) : forward_mask(group);
    // column_slot is linear over XOR. Hoist the part shared by all registers.
    const int base_row = Before != Inverse ? h*256 + lane/32 : group*16 + mask;
    const int base = column_slot(base_row*16 + lane%16);
    constexpr int stride = Before != Inverse ? 256 : 16;
    #pragma unroll
    for (int i = 0; i < 16; ++i) {
        const int pos = base ^ column_slot(i*stride);
        if constexpr (Before) scratch[pos] = x[i];
        else x[i] = scratch[pos];
    }
}

template<int Kind, int Shift>
CUBE_STEP void center(S* x, const Tail& w, S q) {
    #pragma unroll
    for (int i = 0; i < 8; ++i) split<Shift, 17>(x[i], x[i+8], w.f, q, false);
    trit_octet::terminal<Kind, Shift>(x, q, w.twist, w.positive, w.negative);
    #pragma unroll
    for (int i = 0; i < 8; ++i) join<Shift, 17>(x[i], x[i+8], w.b, q, false);
}

// Use the binary middle's 17-vector padded rows, with new orientation masks.
struct alignas(16) Tile { S v[4]; };

CUBE_STEP int outer_lane(int lane) {
    return (lane & 215) | ((lane & 8)<<2) | ((lane & 32)>>2);
}

template<int Stride, bool Store>
CUBE_STEP void move(S* x, Tile* scratch, int lane, int mask) {
    if constexpr (Stride == 16) {
        #pragma unroll
        for (int i = 0; i < 16; i += 4) {
            const int pos = 68*(lane>>4) + 17*((i^mask)>>2) + (lane&15);
            if constexpr (Store) scratch[pos] = {{x[i], x[i+1], x[i+2], x[i+3]}};
            else {
                const Tile words = scratch[pos];
                #pragma unroll
                for (int j = 0; j < 4; ++j) x[i+j] = words.v[j];
            }
        }
    } else {
        const int outer = outer_lane(lane);
        #pragma unroll
        for (int i = 0; i < 16; ++i) {
            const int pos = Stride == 1 ? 17*(lane>>2)+(i^mask) :
                            17*(outer>>6)+(outer&15)+68*(i^mask);
            const int cell = Stride == 1 ? lane&3 : (outer>>4)&3;
            if constexpr (Store) scratch[pos].v[cell] = x[i];
            else x[i] = scratch[pos].v[cell];
        }
    }
}

#if defined(__CUDACC__)
template<int From, int To>
CUBE_STEP void reorder(S* x, Tile* scratch, int lane, int source, int destination) {
    move<From, true>(x, scratch, lane, source);
    if constexpr (From == 1 || To == 1) __syncwarp();
    else __syncthreads();
    move<To, false>(x, scratch, lane, destination);
    // Each word's next writer is its last reader in this schedule.
}

template<int Shift, bool Inverse, bool Prefix>
__global__ __launch_bounds__(512, 2)
void column_probe(S* data, const Column* __restrict__ tables, int field, S q) {
    __shared__ S scratch[8192];
    const int lane = threadIdx.x;
    const int h = (lane>>4)&1;
    const int degree = lane & 7;
    const int row = Inverse ? lane/16 : lane/32 + 16*h;
    const int output_row = Inverse ? lane/32 + 16*h : lane/16;
    const int block = blockIdx.x;
    S* base = data + ((block/2)*fields+field)*plane + (block&1)*16 + lane%16;
    const Column& col = tables[field];
    S x[16], y[16];
    #pragma unroll
    for (int i = 0; i < 16; ++i)
        x[i] = base[32*(row + 32*i)];
    if constexpr (!Inverse) {
        entry<Shift, Prefix>(x, col, q, degree);
        exchange<false>(y, x, h);
        run<Shift, 1, false, Prefix>(y, col.f, h, q, &col, degree);
        transpose<true, false>(y, scratch, lane);
    } else {
        run<Shift, 5, true>(x, col.b, lane/16, q);
        transpose<true, true>(x, scratch, lane);
    }
    __syncthreads();
    if constexpr (!Inverse) {
        transpose<false, false>(x, scratch, lane);
        run<Shift, 5, false>(x, col.f, lane/16, q);
    } else {
        transpose<false, true>(y, scratch, lane);
        run<Shift, 1, true>(y, col.b, h, q);
        exchange<true>(x, y, h);
        output(x, col, q, degree);
    }
    #pragma unroll
    for (int i = 0; i < 16; ++i) base[32*(output_row + 32*i)] = x[i];
}

template<int Mask>
CUBE_STEP int tile_offset(int i, int mask) {
    constexpr int stride = 8*fields*plane;
    return ((i & Mask) ^ mask)*stride + (i & ~Mask)*stride;
}

template<int Kind, int Shift>
__global__ __launch_bounds__(256, 3)
void middle_probe(S* data, const Bank* __restrict__ roots, int field, S q) {
    __shared__ Tile scratch[1088];
    const int lane = threadIdx.x;
    const int physical = blockIdx.x;
    const int row = (physical%32)*16 + physical/32;
    const int outer = outer_lane(lane);
    const int sub = row*16 + lane/16;
    const int start = row*256 + lane;
    S* current = data + ((outer/32)*fields+field)*plane + physical*32 + outer%32;
    const Bank& bank = roots[field];
    S x[16];
    #pragma unroll
    for (int i = 0; i < 16; ++i)
        x[i] = current[tile_offset<4>(i, forward_mask(row))];
    run<Shift, 9, false>(x, bank.f, row, q);
    reorder<256, 16>(x, scratch, lane, 0, forward_mask(sub));
    run<Shift, 13, false>(x, bank.f, sub, q);
    reorder<16, 1>(x, scratch, lane, 0, 0);
    center<Kind, Shift>(x, bank.last[start], q);
    reorder<1, 16>(x, scratch, lane, 0, 0);
    run<Shift, 13, true>(x, bank.b, sub, q);
    reorder<16, 256>(x, scratch, lane, inverse_mask(sub), 0);
    run<Shift, 9, true>(x, bank.b, row, q);
    #pragma unroll
    for (int i = 0; i < 16; ++i)
        current[tile_offset<12>(i, inverse_mask(row))] = x[i];
}
#endif
} // namespace trit_wings
#undef CUBE_STEP
