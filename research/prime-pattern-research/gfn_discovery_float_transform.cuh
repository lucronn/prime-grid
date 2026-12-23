// Four 24-bit fields, each with its own bank. The same register routines
// run in the CPU block replay and the isolated sm_75 device builds.
#pragma once
#include "gfn_discovery_float_ops.h"
namespace float_ntt {
using float_pack::Split;

// Both launches use grid.y=2. The upper pair requires additional folds.
template<bool Small>
FLOAT_INLINE int field_index(int y) {
    return (Small ? 0 : 2)+y;
}

struct alignas(16) Twin { Root a, b; };
template<int Base>
struct Level {
    Twin packets[2][8][Base];
};
struct alignas(32) Bank {
    Level<2> first;
    Level<32> second;
    Level<512> third;
    Level<8192> fourth;
    float terminal[131072];
    Field field;
};

// Give every butterfly compile-time register indices. A runtime depth
// leaves partially rolled loops and per-thread arrays in local memory.
template<bool Inverse, bool Small, int Depth, int Base>
FLOAT_INLINE void layer16(float* x, Field f, const Level<Base>& table, int start) {
    constexpr int half = 8>>Depth;
    constexpr bool lazy = Small && (Inverse || Depth%2==1);
    #pragma unroll
    for (int j=0; j<8; ++j) {
        const int node = (1<<Depth)+j/half;
        const Twin pair = table.packets[Inverse][node/2][start];
        const Root w = node%2 ? pair.b : pair.a;
        const int i = j+j/half*half;
        butterfly<Inverse>(x[i],x[i+half],w,f,lazy);
    }
}

template<bool Inverse, bool Small, int Base>
FLOAT_INLINE void run(float* x, Field f, const Level<Base>& table, int start) {
    layer16<Inverse,Small,Inverse ? 3 : 0>(x,f,table,start);
    layer16<Inverse,Small,Inverse ? 2 : 1>(x,f,table,start);
    layer16<Inverse,Small,Inverse ? 1 : 2>(x,f,table,start);
    layer16<Inverse,Small,Inverse ? 0 : 3>(x,f,table,start);
}

template<bool Inverse, bool Small>
FLOAT_INLINE void first_layer(float* x, Field f, Root w) {
    #pragma unroll
    for (int i=0; i<8; ++i) butterfly<Inverse>(x[i],x[i+8],w,f,Small);
}

// Each lane keeps eight values and receives eight from its partner.
// In host mode the caller supplies a snapshot of the other lane.
template<bool Inverse>
FLOAT_INLINE void wings(const float* x, float* y, int lane, const float* partner) {
    const bool upper = (lane&16)!=0;
    #pragma unroll
    for (int i=0; i<8; ++i) {
        const int a = Inverse ? 2*i : i;
        const int b = Inverse ? 2*i+1 : 8+i;
#if defined(__CUDA_ARCH__)
        const float v = __shfl_xor_sync(0xffffffffu,upper ? x[a] : x[b],16);
#else
        const float v = upper ? partner[b] : partner[a];
#endif
        y[Inverse ? i : 2*i] = upper ? v : x[a];
        y[Inverse ? i+8 : 2*i+1] = upper ? x[b] : v;
    }
}

template<bool Outer>
FLOAT_INLINE int column_slot(int t, int d) {
    const int h = Outer ? (t&16)+d : t/16;
    // position<false> exchanged row bits 0 and 4 on the carry side.
    const int r = Outer ? (((t>>4)&14) | ((t>>8)&1)) : d;
    const int raw = (h*16+r)*16+t%16;
    return raw^(raw>>4)^(h&16);
}

template<bool Small>
FLOAT_INLINE void load_outer(float* x, const float* scratch, const Bank& bank, int t) {
    #pragma unroll
    for (int i=0; i<16; ++i) x[i] = scratch[column_slot<true>(t,i)];
    run<true,Small>(x,bank.field,bank.first,(t>>4)&1);
}

template<bool Inverse, bool Small>
FLOAT_INLINE void outer(float* x, float* scratch, const Bank& bank, int t,
                        const float* partner=nullptr) {
    float y[16];
    if constexpr (Inverse) {
        wings<true>(x,y,t,partner);
        first_layer<true,Small>(y,bank.field,bank.first.packets[1][0][(t>>4)&1].a);
        #pragma unroll
        for (int i=0; i<16; ++i) x[i] = y[i];
    } else {
        wings<false>(x,y,t,partner);
        run<false,Small>(y,bank.field,bank.first,(t>>4)&1);
        #pragma unroll
        for (int i=0; i<16; ++i) scratch[column_slot<true>(t,i)] = y[i];
    }
}

template<bool Inverse, bool Small>
FLOAT_INLINE void inner(float* x, float* scratch, const Bank& bank, int t) {
    if constexpr (!Inverse) {
        #pragma unroll
        for (int i=0; i<16; ++i) x[i] = scratch[column_slot<false>(t,i)];
    }
    run<Inverse,Small>(x,bank.field,bank.second,t/16);
    if constexpr (Inverse) {
        #pragma unroll
        for (int i=0; i<16; ++i) scratch[column_slot<false>(t,i)] = x[i];
    }
}

template<bool Small>
FLOAT_INLINE void terminal(float* p, const Bank& bank, int node) {
    const Field f = bank.field;
    const Root w = Root::from_ratio(bank.terminal[node],f.q);
    const Root reverse = Root::from_ratio(bank.terminal[131071-node],f.q);
    first_layer<false,true>(p,f,w);
    octet(p,w,false,f);
    octet(p+8,w,true,f);
    first_layer<true,Small>(p,f,reverse);
}

template<bool Read, int Stride>
FLOAT_INLINE void transfer(float* x, float* scratch, int t) {
    #pragma unroll
    for (int i=0; i<16; ++i) {
        const int at = address<Stride>(t,i);
        if constexpr (Read) x[i] = scratch[at];
        else scratch[at] = x[i];
    }
}

#if defined(__CUDACC__) || defined(__CUDA__)
template<int From, int To>
__device__ __forceinline__ void reorder(float* x, float* scratch, int t) {
    transfer<false,From>(x,scratch,t);
    if constexpr (From==1 || To==1) __syncwarp();
    else __syncthreads();
    transfer<true,To>(x,scratch,t);
}

template<bool Inverse, bool Small>
__global__ void __launch_bounds__(512,2) columns(Split data, const Bank* __restrict__ banks) {
    __shared__ float scratch[8192];
    const int field = field_index<Small>(blockIdx.y);
    const Bank& bank = banks[field];
    const int t = threadIdx.x;
    const int base = (blockIdx.x*4+field)*float_pack::span+t;
    float x[16];
    #pragma unroll
    for (int i=0; i<16; ++i) {
        const float v = float(data.load(base+512*i));
        x[i] = Inverse ? v : bank.field.fold(v);
    }
    if constexpr (Inverse) inner<true,Small>(x,scratch,bank,t);
    else {
        first_layer<false,Small>(x,bank.field,bank.first.packets[0][0][(t>>4)&1].a);
        outer<false,Small>(x,scratch,bank,t);
    }
    __syncthreads();
    if constexpr (Inverse) {
        load_outer<Small>(x,scratch,bank,t);
        outer<true,Small>(x,scratch,bank,t);
    } else inner<false,Small>(x,scratch,bank,t);
    #pragma unroll
    for (int i=0; i<16; ++i) data.store(base+512*i,int(x[i]));
}

// 768 models the register budget for an additional 256 integer lanes.
// The isolated middle itself always uses 512 threads.
template<bool Small, int ResidentThreads>
__global__ void __launch_bounds__(ResidentThreads,1) middle(Split data, const Bank* __restrict__ banks) {
    __shared__ float scratch[8192];
    const int field = field_index<Small>(blockIdx.y);
    const Bank& bank = banks[field];
    const int t = threadIdx.x;
    const int physical = 2*int(blockIdx.x);
    const int row = (physical%32)*16+physical/32;
    const int start = physical+((t>>4)&1);
    const int natural = row+16*(t/256);
    const int sub = 16*natural+(t/16)%16;
    const int base = (t/32*4+field)*float_pack::span+physical*16+t%32;
    constexpr int stride = 16*4*float_pack::span;
    float x[16];
    #pragma unroll
    for (int i=0; i<16; ++i) x[i] = float(data.load(base+i*stride));
    run<false,Small>(x,bank.field,bank.third,start);
    reorder<256,16>(x,scratch,t);
    run<false,Small>(x,bank.field,bank.fourth,sub);
    reorder<16,1>(x,scratch,t);
    terminal<Small>(x,bank,natural*256+t%256);
    // Recompute inverse addresses rather than keeping all forward
    // indices live across the octets. This avoids spills at 80 registers.
    int lane;
    asm volatile("mov.u32 %0, %%tid.x;" : "=r"(lane));
    reorder<1,16>(x,scratch,lane);
    run<true,Small>(x,bank.field,bank.fourth,sub);
    reorder<16,256>(x,scratch,lane);
    run<true,Small>(x,bank.field,bank.third,start);
    #pragma unroll
    for (int i=0; i<16; ++i) data.store(base+i*stride,int(x[i]));
}
#endif
} // namespace float_ntt
