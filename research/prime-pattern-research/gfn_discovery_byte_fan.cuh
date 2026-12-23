#pragma once
#include <gfn_skipped_pair_transform.cuh>

#if defined(__CUDACC__) || defined(__CUDA__)
#define FAN_INLINE __device__ __forceinline__
#else
#define FAN_INLINE inline
#endif

namespace fan {
using namespace folded_transform::detail;
using folded_transform::Bank;
using folded_transform::Compact;
using folded_transform::Root;
using folded_transform::RootTwin;
using folded_transform::S;
using folded_transform::U;

struct alignas(8) Duo { S a,b; };
struct alignas(16) Quad { Duo pair[2]; };
struct alignas(16) Four { U word[4]; };
struct alignas(8) Two { U word[2]; };
struct alignas(32) Panel {
    Four head[32];
    Two tail[32];
    RootTwin first[4], last[2][4];
    Root unit;
    U shift;
};
static_assert(sizeof(Duo)==8 && sizeof(Quad)==16 && sizeof(Panel)==992);
struct Frame { S x[2][4][2]; };
struct Coefficients { Four head; Two tail; };

// The host supplies a group of four lanes. The GPU supplies only the
// caller's registers and uses the hardware's matrix operand distribution.
template<int Index>
FAN_INLINE Duo product(const Frame* group, int v, int bit, int t,
                       const Coefficients* weight, Duo seed) {
    constexpr int part = Index >= 2;
#if defined(__CUDACC__) || defined(__CUDA__)
    const U input = U(group->x[part][v][bit]);
    const U column = Index<4 ? weight->head.word[Index] : weight->tail.word[Index-4];
    Duo result;
    asm("mma.sync.aligned.m8n8k16.row.col.s32.u8.s8.s32 {%0,%1}, {%2}, {%3}, {%4,%5};"
        : "=r"(result.a), "=r"(result.b)
        : "r"(input), "r"(column), "r"(seed.a), "r"(seed.b));
    return result;
#else
    for (int slot=0; slot<4; ++slot) {
        U input = U(group[slot].x[part][v][bit]);
        for (int d=0; d<2; ++d) {
            const auto& row = weight[4*(2*t+d)+slot];
            const U column = Index<4 ? row.head.word[Index] : row.tail.word[Index-4];
            for (int j=0; j<4; ++j)
                (d ? seed.b : seed.a) += S((input >> (8*j)) & 255)*int8_t(column >> (8*j));
        }
    }
    return seed;
#endif
}

FAN_INLINE S pack(Duo a) { return a.a+256*a.b; }

template<bool Inverse>
FAN_INLINE Frame evaluate(const Frame* group, int t, const Coefficients* weights, Root unit, S q) {
    const Root other = Inverse ? Root{-unit.value,-unit.quotient} : unit;
    Frame result;
    #pragma unroll
    for (int v=0; v<4; ++v) {
        #pragma unroll
        for (int bit=0; bit<2; ++bit) {
            const Duo lo = product<0>(group,v,bit,t,weights,{0,0});
            const Duo hi = product<1>(group,v,bit,t,weights,{0,0});
            const S a = pack(product<2>(group,v,bit,t,weights,lo));
            const S b = pack(product<3>(group,v,bit,t,weights,hi));
            const S c = pack(product<4>(group,v,bit,t,weights,lo));
            const S d = pack(product<5>(group,v,bit,t,weights,hi));
            result.x[0][v][bit] = a+parity_oriented::times(b,unit,q);
            result.x[1][v][bit] = (Inverse ? d : c)+parity_oriented::times(Inverse ? c : d,other,q);
        }
    }
    return result;
}

// Each inverse arm returns the two words already translated by a multiple
// of q. The offset is included in the two existing product addends.
FAN_INLINE void encode_join(S& a, S& b, Root root, S q, bool swap, U shift) {
    const S delta = b-a;
    const U plain = U(a)+U(b)+(shift-U(q));
    const U partial = U(delta)*U(root.value)+shift;
    const U high = U(parity_oriented::rounded_high(delta,root.quotient));
    const S weighted = S(partial-high*U(q));
    a = swap ? weighted : S(plain);
    b = swap ? S(plain) : weighted;
}

template<bool Inverse>
FAN_INLINE void neighbors(Frame& data, const Panel* panel, S q, int t) {
    const auto parent = panel->first[t];
    #pragma unroll
    for (int side=0; side<2; ++side) {
        const Root w = side ? parent.b : parent.a;
        const auto child = panel->last[side][t];
        auto& x = data.x[side];
        #pragma unroll
        for (int b=0; b<2; ++b) {
            if constexpr (Inverse) {
                join<false>(x[0][b],x[1][b],child.a,q,-q,false,false,false,false);
                join<false>(x[2][b],x[3][b],child.b,q,-q,true,false,false,false);
                encode_join(x[0][b],x[2][b],w,q,t&1,panel->shift);
                encode_join(x[1][b],x[3][b],w,q,t&1,panel->shift);
            } else {
                // The table negates w on swapped lanes. The second
                // subtree can keep an extra minus sign until squaring.
                #pragma unroll
                for (int j=0; j<2; ++j) {
                    const S a = x[j][b], c = x[j+2][b];
                    x[j][b] = (t&1) ? c : a;
                    x[j+2][b] = (t&1) ? a : c;
                    split(x[j][b],x[j+2][b],w,q,-q,false,true);
                }
                split(x[0][b],x[1][b],child.a,q,-q,side,true);
                split(x[2][b],x[3][b],child.b,q,-q,side,true);
            }
        }
    }
}

template<bool Inverse>
FAN_INLINE int outer_slot(int lane, int side, int half) {
    const int group = (lane>>2)&7, t = lane&3;
    const int lower = ((lane>>5)&7) ^ (Inverse ? 0 : 4*half);
    return 8*(32*lower+16*(lane>>8)+8*side+2*t+half)+(group^(2*t));
}

template<bool Inverse>
FAN_INLINE void transfer(Frame& data, Quad* scratch, int lane) {
    #pragma unroll
    for (int side=0; side<2; ++side) {
        #pragma unroll
        for (int half=0; half<2; ++half) {
            const int base = outer_slot<Inverse>(lane,0,Inverse ? 0 : half);
            auto& vector = scratch[base+64*side+(Inverse ? 8*half : 0)];
            auto& a = data.x[side][2*half];
            auto& b = data.x[side][2*half+1];
            if constexpr (Inverse) {
                const Quad packet = vector;
                a[0] = packet.pair[0].a;
                a[1] = packet.pair[0].b;
                b[0] = packet.pair[1].a;
                b[1] = packet.pair[1].b;
            } else {
                vector = Quad{{{a[0],a[1]},{b[0],b[1]}}};
            }
        }
    }
}

template<bool Inverse>
FAN_INLINE int outside(int lane, int side, int v, int bit) {
    const int c = ((lane>>2)&7)+8*(lane>>8);
    const int l = 2*((lane>>5)&7)+bit;
    const int t = lane&3;
    // Physical K indexes 0,1,4,5 and 2,3,6,7 give natural powers
    // 0,4,2,6 and 1,5,3,7. Its inverse outputs are adjacent pairs.
    const int power = Inverse ? t+4*side : 4*(t&1)+(t&2)+side;
    return 32*(64*power+16*v+l)+c;
}

template<bool Inverse>
FAN_INLINE Frame read(const U* data, Quad* scratch, const Panel* panel, int lane, S q) {
    Frame input;
    if constexpr (Inverse) {
        transfer<true>(input,scratch,lane);
        neighbors<true>(input,panel,q,lane&3);
    } else {
        const U* base = data+outside<false>(lane,0,0,0);
        #pragma unroll
        for (int side=0; side<2; ++side)
            #pragma unroll
            for (int v=0; v<4; ++v)
                #pragma unroll
                for (int bit=0; bit<2; ++bit)
                    input.x[side][v][bit] = S(base[32*(64*side+16*v+bit)]);
    }
    return input;
}

template<bool Inverse>
FAN_INLINE void write(U* data, Quad* scratch, const Panel* panel, int lane, S q, Frame result) {
    if constexpr (Inverse) {
        U* base = data+outside<true>(lane,0,0,0);
        #pragma unroll
        for (int side=0; side<2; ++side)
            #pragma unroll
            for (int v=0; v<4; ++v)
                #pragma unroll
                for (int bit=0; bit<2; ++bit)
                    base[32*(256*side+16*v+bit)] = U(result.x[side][v][bit]);
    } else {
        neighbors<false>(result,panel,q,lane&3);
        transfer<false>(result,scratch,lane);
    }
}

FAN_INLINE int branch(int lane) { return 2*(lane>>5)+((lane>>3)&1); }
FAN_INLINE int column(int lane) { return (lane&7)+((lane>>1)&8); }

template<bool Inverse>
FAN_INLINE int inner_slot(int lane, int index) {
    const int j = branch(lane), c = column(lane);
    const int t = Inverse ? ((j>>2)&3) : (j>>3);
    const int side = Inverse ? (j>>4) : ((j>>2)&1);
    const int lower = index ^ ((j&1)*(Inverse ? 4 : 2));
    return 8*(32*lower+16*(c>>3)+8*side+2*t+((j>>1)&1))+((c&7)^(2*t));
}

template<bool Inverse, class Roots>
FAN_INLINE void inner(U* data, Quad* scratch, const Roots* bank, int lane, S q) {
    const int j = branch(lane);
    const int base = 32*j+column(lane);
    S words[16];
    #pragma unroll
    for (int r=0; r<8; ++r) {
        if constexpr (Inverse) {
            words[2*r] = S(data[base+2048*r]);
            words[2*r+1] = S(data[base+2048*r+1024]);
        } else {
            const int address = inner_slot<false>(lane,r&2)+256*(r&5);
            const Duo packet = scratch[address].pair[j&1];
            words[2*r] = packet.a;
            words[2*r+1] = packet.b;
        }
    }
    ColumnWords input;
    static_assert(sizeof(words)==sizeof(input));
    __builtin_memcpy(&input,words,sizeof(input));
    const auto result = column_run<Inverse,4,32>(input,q,bank,32+j);
    __builtin_memcpy(words,&result,sizeof(result));
    #pragma unroll
    for (int r=0; r<8; ++r) {
        if constexpr (Inverse) {
            const int address = inner_slot<true>(lane,r&4)+256*(r&3);
            scratch[address].pair[j&1] = {words[2*r],words[2*r+1]};
        } else {
            data[base+2048*r] = U(words[2*r]);
            data[base+2048*r+1024] = U(words[2*r+1]);
        }
    }
}
} // namespace fan
#undef FAN_INLINE
