// Two signed levels in front of the compact inner transpose. One 1024-thread
// block owns 4 contiguous logical children of a 7-bit prefix in one field.
#pragma once
#include <gfn_pair_transform.cuh>

namespace local_middle {
namespace tr = pair_transform::detail;
using pair_transform::Bank;
using pair_transform::RootTwin;
using tr::TileWord;
using oriented::Root;
using oriented::S;
using oriented::U;

#if defined(__CUDACC__) || defined(__CUDA__)
#define LOCAL_STEP __device__ __forceinline__
#else
#define LOCAL_STEP inline
#endif

struct alignas(32) Packet {
    Root forward7[128];
    RootTwin forward8[128][2];
    Root inverse8[128][4];
    Root inverse7[128][2];
};
static_assert(sizeof(Packet) == 128*11*8);

inline Root oriented_root(Root value, bool negate) {
    return negate ? Root{-value.value,-value.quotient} : value;
}

// Prepare only the extra two levels. All previous root indices stay valid.
inline Packet pack(const Root* natural) {
    Packet result;
    for (int p=0; p<128; ++p) {
        result.forward7[p] = natural[(p&2) ? 255-p : 128+p];
        const Root back = natural[(p&1) ? 128+p : 255-p];
        for (int a=0; a<2; ++a) {
            const auto forward = [&](int b) {
                const int i = 2*p+b;
                return natural[(i&2) ? 511-i : 256+i];
            };
            result.forward8[p][a] = {forward(a),forward(1-a)};
            result.inverse7[p][a] = oriented_root(back,a==(p&1));
            const Root w = natural[a ? 256+2*p+a : 511-2*p-a];
            for (int v=0; v<2; ++v)
                result.inverse8[p][2*a+v] = oriented_root(w,v==a);
        }
    }
    return result;
}

constexpr int tile = 4096*pair_transform::fields;
constexpr int step = 8*tile;
constexpr int strip = 128*tile;
constexpr int shared_bytes = 4096*sizeof(TileWord);
static_assert(shared_bytes==65536 && alignof(TileWord)==16);

LOCAL_STEP int origin(int field, int p, int lane) {
    const int warp = lane>>5;
    return (32*(warp&3)+(warp>>2))*tile + 4096*field + 32*p;
}

struct Pair { S stay, send; };

// The lane's high sibling bit selects the child staying here. Keep the
// original signed floor product. Only its completed low word changes sign.
template<bool Reverse>
LOCAL_STEP Pair seventh(S plain, S other, Root w, S q, int a) {
    const U x = U(tr::fold(plain,-q));
    const U t = U(tr::floor_times(other,w,q));
    const U sign = 1u-2u*U(a);
    if constexpr (Reverse) {
        const U z = sign*x + U(a)*U(q);
        return {S(z-t),S(U(q)-z-t)};
    }
    const U z = sign*t - U(1-a)*U(q);
    return {S(x+z),S(x-z-U(q))};
}

template<bool Reverse>
LOCAL_STEP Pair eighth(S plain, S other, Root w, S q, int v) {
    const U t = U(oriented::times(other,w,q));
    const U sign = 1u-2u*U(v);
    if constexpr (Reverse) {
        const U stay = sign*U(plain)-t;
        return {S(stay),S(0u-t-t-stay)};
    }
    const U stay = U(plain)+sign*t;
    return {S(stay),S(2u*U(plain)-stay)};
}

template<int Order>
LOCAL_STEP Pair load_pair(const U* data, int j, Root w, S q, int a) {
    const S x = S(data[step*j+Order*strip]);
    const S y = S(data[step*j+(Order^2)*strip]);
    return seventh<(Order&2)!=0>(x,y,w,q,a);
}

LOCAL_STEP Pair undo8(S local, S peer, Root w, S q) {
    return {tr::fold(S(U(local)+U(peer)),-q),tr::floor_times(S(U(local)-U(peer)),w,q)};
}

LOCAL_STEP Pair undo7(S local, S peer, Root w, S q) {
    return {S(U(local)+U(peer)-U(q)),oriented::times(S(U(local)-U(peer)),w,q)};
}

LOCAL_STEP int output(int lane, int j) {
    // g = 8*v+j. The high sibling a supplies strip parity.
    return ((lane>>4)&1)*strip + (j&3)*step + 2*(lane&8) + 2*(j&4) + (lane&7);
}

// At stride 256 four siblings occupy a warp. At strides 16 and 1 each
// warp is inside a single 4096-word child. XOR the word component with
// the child only at the two outer transfers.
LOCAL_STEP int pitch9(int c, int h) {
    const int j = c&7;
    return (9*j+h*(1+((j+1)&8)))&63;
}

template<int Stride>
LOCAL_STEP int scalar(int lane, int i) {
    static_assert(Stride==256 || Stride==1);
    if constexpr (Stride==256) {
        const int child = (lane>>3)&3;
        const int r = lane>>6;
        const int h = 4*(i&1)+(r>>2);
        const int base = 1024*child+128*(i>>1)+2*(lane&32);
        return 4*(base+pitch9(lane,h))+((r&3)^child);
    }
    const int h = (lane>>2)&7;
    const int vector = 128*(lane>>5)+8*(i&8)+pitch9(i,h);
    return 4*vector+(lane&3);
}

LOCAL_STEP int vector_index(int lane, int digit) {
    const int h = ((lane>>2)&4)+(digit>>2);
    return 128*(lane>>5)+8*(lane&8)+pitch9(lane,h);
}

template<bool Store, int Rotate>
LOCAL_STEP void vectors(S* x, TileWord* memory, int lane, int mask) {
    #pragma unroll
    for (int i=0; i<16; i+=4) {
        auto& at = memory[vector_index(lane,i^mask)];
        if constexpr (Store) {
            at = TileWord{{x[i+Rotate],x[i+(1^Rotate)],x[i+(2^Rotate)],x[i+(3^Rotate)]}};
        } else {
            const TileWord load = at;
            #pragma unroll
            for (int j=0; j<4; ++j) x[i+(j^Rotate)] = load.v[j];
        }
    }
}

template<int Stride, bool Store, bool Boundary>
LOCAL_STEP void port(S* x, TileWord* memory, int lane, int mask) {
    if constexpr (Stride==16) {
        if (!Boundary || lane<256) vectors<Store,0>(x,memory,lane,mask);
        else if (lane<512) vectors<Store,1>(x,memory,lane,mask);
        else if (lane<768) vectors<Store,2>(x,memory,lane,mask);
        else vectors<Store,3>(x,memory,lane,mask);
    } else {
        #pragma unroll
        for (int i=0; i<16; ++i) {
            const int addr = scalar<Stride>(lane,i^mask);
            S& at = memory[addr/4].v[addr%4];
            if constexpr (Store) at = x[i];
            else x[i] = at;
        }
    }
}

#if defined(__CUDACC__) || defined(__CUDA__)
template<int From, int To>
LOCAL_STEP void exchange(S* x, TileWord* memory, int lane, int put, int get) {
    constexpr bool outer = From==256 || To==256;
    port<From,true,outer>(x,memory,lane,put);
    if constexpr (outer) __syncthreads();
    else __syncwarp(0xffffffffu);
    port<To,false,outer>(x,memory,lane,get);
}

template<int Order, bool Direct>
LOCAL_STEP void front(S* x, const U* data, const Packet& pack, int p, int lane, S q) {
    constexpr bool reverse = Order&1;
    const int a = (lane>>4)&1, v = (lane>>3)&1;
    const Root first = pack.forward7[p];
    const RootTwin children = pack.forward8[p][a];
    #pragma unroll
    for (int j=0; j<4; ++j) {
        const Pair u = load_pair<Order>(data,j,first,q,a);
        const Pair w = load_pair<Order^1>(data,j,first,q,a);
        const auto low = eighth<reverse>(u.stay,w.stay,children.a,q,v);
        x[j] = low.stay;
        x[j+4] = __shfl_xor_sync(0xffffffffu,low.send,8);
        if constexpr (Direct) {
            const auto high = eighth<reverse>(u.send,w.send,children.b,q,v);
            x[j+8] = __shfl_xor_sync(0xffffffffu,high.stay,16);
            x[j+12] = __shfl_xor_sync(0xffffffffu,high.send,24);
        } else {
            const S plain = __shfl_xor_sync(0xffffffffu,u.send,16);
            const S other = __shfl_xor_sync(0xffffffffu,w.send,16);
            const auto high = eighth<reverse>(plain,other,children.a,q,v);
            x[j+8] = high.stay;
            x[j+12] = __shfl_xor_sync(0xffffffffu,high.send,8);
        }
    }
}

LOCAL_STEP void back(U* data, const S* x, const Packet& pack, int p, int lane, S q) {
    const int u = (lane>>3)&3;
    const Root w8 = pack.inverse8[p][u];
    const Root w7 = pack.inverse7[p][u>>1];
    #pragma unroll
    for (int j=0; j<8; ++j) {
        const S other8 = __shfl_xor_sync(0xffffffffu,x[j+8],8);
        const auto join8 = undo8(x[j],other8,w8,q);
        const S other7 = __shfl_xor_sync(0xffffffffu,join8.send,16);
        const auto join7 = undo7(join8.stay,other7,w7,q);
        const int at = output(lane,j);
        data[at+2*(p&1)*strip] = U(join7.stay);
        data[at+2*(1-(p&1))*strip] = U(join7.send);
    }
}

__global__ void __launch_bounds__(1024,1) middle(
        U* dst, const U* src, const Bank* roots, const Packet* packets) {
    extern __shared__ TileWord memory[];
    const int lane = threadIdx.x;
    const int field = blockIdx.y;
    const int p = (blockIdx.x>>1)^((blockIdx.x&1) ? 127 : 0);
    const int base = origin(field,p,lane);
    const Bank* table = roots+field;
    const Packet& pack = packets[field];
    const S q = table->first[0].value;
    const int first = 512+4*p;
    const int row = first+((lane>>3)&3);
    const int sub = 16*first+lane/16;
    const int start = 256*first+lane;
    S x[16];
    const U* input = src+base+(lane&31);
    switch (p&3) {
        case 0: front<0,LOCAL_DIRECT>(x,input,pack,p,lane,q); break;
        case 1: front<1,LOCAL_DIRECT>(x,input,pack,p,lane,q); break;
        case 2: front<2,LOCAL_DIRECT>(x,input,pack,p,lane,q); break;
        default: front<3,LOCAL_DIRECT>(x,input,pack,p,lane,q); break;
    }
    tr::run<false,4,512>(x,q,table,row);
    exchange<256,16>(x,memory,lane,0,tr::forward_mask(sub));
    tr::run<false,4,8192>(x,q,table,sub);
    exchange<16,1>(x,memory,lane,0,(start&2)*4);
    tr::run<false,1,131072>(x,q,table,start);
    tr::terminal(x,q,table,start);
    exchange<1,16>(x,memory,lane,0,0);
    tr::run<true,4,8192>(x,q,table,sub);
    exchange<16,256>(x,memory,lane,tr::inverse_mask(sub),0);
    tr::run<true,4,512>(x,q,table,row);
    back(dst+base,x,pack,p,lane,q);
}
#endif
#undef LOCAL_STEP
} // namespace local_middle
