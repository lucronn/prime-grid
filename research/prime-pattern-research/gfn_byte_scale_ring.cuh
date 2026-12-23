// Replaces the carry storage and helpers of the generated split-ring kernel.
#define BYTE_INLINE __device__ __forceinline__
using Wide = unsigned long long;

struct alignas(16) Quad {
    U x, y, z, w;
};

struct Catalog {
    U panel[18][32];
    Quad bias[3][4], field[3][4];
};

struct Projection {
    oct_carry::Row high, low, fraction_high, fraction_low;
    I last;
    S reciprocal, initial;
    U pairs[11];
};

template<int A>
BYTE_INLINE constexpr Projection factors();

#include "gfn_byte_scale_plan.h"

struct CarryStorage {
    Quad transpose[warps][32];
    I high[warps][33], low[warps][33];
    S previous[3][warps][9][4];
    Catalog catalog;
};

union Storage {
    S column[8192];
    CarryStorage carry;
};
static_assert(sizeof(CarryStorage)==26240 && sizeof(Storage)==32768);

BYTE_INLINE Wide shared_address(const void* p) {
    Wide address;
    asm("cvta.to.shared.u64 %0, %1;" : "=l"(address) : "l"(p));
    return address;
}

BYTE_INLINE Quad load4(const Quad* ptr) {
    Quad v;
    asm volatile("ld.shared.v4.b32 {%0,%1,%2,%3}, [%4];"
                 : "=r"(v.x), "=r"(v.y), "=r"(v.z), "=r"(v.w)
                 : "l"(shared_address(ptr)) : "memory");
    return v;
}

BYTE_INLINE void stage(Quad* dest, const Quad& v) {
    asm volatile("st.shared.v4.b32 [%0], {%1,%2,%3,%4};"
                 :: "l"(shared_address(dest)), "r"(v.x), "r"(v.y), "r"(v.z), "r"(v.w)
                 : "memory");
}

template<int A>
BYTE_INLINE void load_catalog(CarryStorage& a, int lane) {
    const Catalog& src = byte_tables[A==3];
    if (lane < 18*32-threads)
        a.catalog.panel[16+lane/32][lane%32] = src.panel[16+lane/32][lane%32];
    a.catalog.panel[lane/32][lane%32] = src.panel[lane/32][lane%32];
    if (lane<12) {
        a.catalog.bias[lane/4][lane%4] = src.bias[lane/4][lane%4];
        a.catalog.field[lane/4][lane%4] = src.field[lane/4][lane%4];
    }
    asm volatile("barrier.sync 2, 512;" ::: "memory");
}

struct Panel {
    U word[18];
};

template<int Start, int End>
BYTE_INLINE void read_panel(Panel& panel, const Catalog& src, int lane) {
    #pragma unroll
    for (int k=Start; k<End; ++k) {
        asm volatile("ld.shared.b32 %0, [%1];" : "=r"(panel.word[k])
                     : "l"(shared_address(&src.panel[k][lane%32])) : "memory");
    }
}

template<int A>
BYTE_INLINE Slope lift(const U* data, int stride, Lift& x) {
    constexpr Projection p = factors<A>();
    #pragma unroll
    for (int j=0; j<fields; ++j) x.t[j] = S(data[j*stride]);
    x.common = 0;
    #pragma unroll
    for (int j=0; j<10; j+=2) x.common += I(x.t[j])*x.t[j+1];
    const I top = oct_carry::dot<true,10>(x.t,p.high,x.common)+I(x.t[10])*p.high.a[10];
    x.t[11] = -oct_carry::high(S((top+p.last/2)>>29),p.reciprocal);
    x.common += I(x.t[10])*x.t[11];
    return {top+x.t[11]*p.last,oct_carry::dot<true>(x.t,p.low,x.common)};
}

template<int A>
BYTE_INLINE void pack(Lift& x, Slope prior, uint16_t draw, Quad* scratch, int lane) {
    constexpr Projection p = factors<A>();
    const I high = oct_carry::dot<true>(x.t,p.fraction_high,x.common)+prior.hi+(I(draw)<<14);
    const I low = oct_carry::dot<true>(x.t,p.fraction_low,x.common)+prior.lo;
    const I small = (high+(low>>24))>>30;
    S u = p.initial;
    #pragma unroll
    for (int j=0; j<fields; ++j) {
        x.t[j] ^= 0x00808080;
        asm("dp2a.hi.s32.s32 %0,%1,%2,%3;" : "=r"(u)
            : "r"(p.pairs[j]), "r"(x.t[j]), "r"(u));
    }
    const U residual = (U(small)-(U(u)<<8))&0xffffffu;
    x.t[11] = S((residual | (U(x.t[11])<<24))^0x00008080u);

    const int leg = lane%4, group = lane/4;
    Quad* dest = scratch+8*leg+(group^(leg*2));
    const int matrix = lane/8;
    const Wide address = shared_address(scratch+8*matrix+((lane%8)^(matrix*2)));
    #pragma unroll
    for (int j=0; j<12; j+=4) {
        if (j) __syncwarp(0xffffffffu);
        stage(dest,{U(x.t[j]),U(x.t[j+1]),U(x.t[j+2]),U(x.t[j+3])});
        __syncwarp(0xffffffffu);
        asm volatile("ldmatrix.sync.aligned.m8n8.x4.shared.b16 {%0,%1,%2,%3}, [%4];"
                     : "=r"(x.t[j]), "=r"(x.t[j+1]), "=r"(x.t[j+2]), "=r"(x.t[j+3])
                     : "l"(address) : "memory");
    }
}

struct Two { S a,b; };

BYTE_INLINE Two mma(S x, U weight, Two c) {
    Two out;
    asm("mma.sync.aligned.m8n8k16.row.col.s32.s8.s8.s32 {%0,%1}, {%2}, {%3}, {%4,%5};"
        : "=r"(out.a), "=r"(out.b)
        : "r"(x), "r"(weight), "r"(c.a), "r"(c.b));
    return out;
}

template<int Tile, int Leg>
BYTE_INLINE S chunk(const Lift& x, const Panel& panel, Two init) {
    #pragma unroll
    for (int b=0; b<3; ++b)
        init = mma(x.t[4*b+Leg],panel.word[3*Tile+b],init);
    return init.a+256*init.b;
}

template<int Group, int Leg>
BYTE_INLINE S quotient(const Lift& x, const Panel& panel, Quad bias, S q) {
    const S lo = chunk<2*Group,Leg>(x,panel,{S(bias.x),S(bias.y)});
    const S hi = chunk<2*Group+1,Leg>(x,panel,{S(bias.z),S(bias.w)});
    return oct_carry::montgomery(I(hi)*65536+U(lo),q,false);
}

BYTE_INLINE U output(S x, S z, S previous, Quad field) {
    const I numerator = I(x^0x00808080)*S(field.y)+I(z)*S(field.z)+previous;
    return U(oct_carry::montgomery(numerator,S(field.x),false));
}

BYTE_INLINE int permute(int row) {
    return (row>>1)+8*(row&1);
}

template<int K>
BYTE_INLINE void seed(const Lift& x, const Panel& panel, CarryStorage& a, int lane) {
    const int slot = lane%4, even = 2*(lane/4);
    const Quad bias = load4(&a.catalog.bias[K][slot]);
    const S q = S(a.catalog.field[K][slot].x);
    const S first = quotient<K,1>(x,panel,bias,q);
    const S second = quotient<K,3>(x,panel,bias,q);
    a.previous[K][permute(even)][8][slot] = first;
    a.previous[K][permute(even+1)][8][slot] = second;
}

template<int A>
BYTE_INLINE void initialize(const U* work, const uint16_t* draws, CarryStorage& a,
                            int first_row, int lane, const Panel& panel) {
    if (lane<32) {
        const int row = lane/2;
        const U index = (U((first_row+row)*pitch)-2+(lane&1))&(length-1);
        Lift x;
        const Slope s = lift<A>(work+index,length,x);
        a.high[0][lane] = s.hi;
        a.low[0][lane] = s.lo;
        if (lane&1) {
            a.high[row][32] = s.hi;
            a.low[row][32] = s.lo;
        }
        __syncwarp(0xffffffffu);
        const Slope prior{a.high[0][lane&30],a.low[0][lane&30]};
        pack<A>(x,prior,draws[index],a.transpose[0],lane);
        seed<0>(x,panel,a,lane);
        seed<1>(x,panel,a,lane);
        seed<2>(x,panel,a,lane);
    }
    asm volatile("barrier.sync 2, 512;" ::: "memory");
}

template<int K>
BYTE_INLINE void quartet(const Lift& x, const Panel& panel, CarryStorage& a,
                         U* dst, int warp, int lane, int t, bool wrap) {
    const int g = lane/4, slot = lane%4;
    const Quad bias = load4(&a.catalog.bias[K][slot]);
    const Quad field = load4(&a.catalog.field[K][slot]);
    const S q = S(field.x);
    const S z3 = quotient<K,3>(x,panel,bias,q);
    auto& edge = a.previous[K][permute(warp)];
    edge[g==7 ? 8*(t&1) : g+1][slot] = z3;
    __syncwarp(0xffffffffu);
    const S original = edge[g ? g : 8*(1-(t&1))][slot];
    S prior = wrap ? -original : original;
    U words[4];
    #pragma unroll
    for (int leg=0; leg<3; ++leg) {
        const S z = leg==0 ? quotient<K,0>(x,panel,bias,q) :
                    leg==1 ? quotient<K,1>(x,panel,bias,q) : quotient<K,2>(x,panel,bias,q);
        words[leg] = output(x.t[4*K+leg],z,prior,field);
        prior = z;
    }
    words[3] = output(x.t[4*K+3],z3,prior,field);
    if (4*K+slot<fields) {
        U* start = dst+(4*K+slot)*plane+4*g;
        asm volatile("st.global.v4.b32 [%0], {%1,%2,%3,%4};"
                     :: "l"(start), "r"(words[0]), "r"(words[1]), "r"(words[2]), "r"(words[3])
                     : "memory");
    }
}

template<int A>
BYTE_INLINE void advance(U* work, U* current, const uint16_t* draws, CarryStorage& a,
                         int first_row, int t, int lane, const Panel& panel) {
    const int warp = lane/32, col = lane%32;
    const int row = first_row+warp;
    const int index = row*pitch+t*width+col;
    const bool held = t==tiles-1;
    Lift x;
    const Slope s = lift<A>(held ? work+index : current+row*width+col,held ? length : plane,x);
    const int out = col==31 ? 32*(t&1) : col+1;
    const int prev = col ? col : 32*(1-(t&1));
    a.high[warp][out] = s.hi;
    a.low[warp][out] = s.lo;
    __syncwarp(0xffffffffu);
    Slope prior{a.high[warp][prev],a.low[warp][prev]};
    if (!index) prior = {-prior.hi,-prior.lo};
    pack<A>(x,prior,draws[index],a.transpose[warp],col);
    U* dst = current+row*width;
    quartet<0>(x,panel,a,dst,warp,col,t,index<4);
    quartet<1>(x,panel,a,dst,warp,col,t,index<4);
    quartet<2>(x,panel,a,dst,warp,col,t,index<4);
}
#undef BYTE_INLINE
