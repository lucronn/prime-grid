#pragma once
#include <stddef.h>
#include <string.h>

#if defined(__CUDACC__) || defined(__CUDA__)
#include <cuda_runtime.h>
#define PAIR_INLINE __device__ __forceinline__
#else
#define PAIR_INLINE inline
#endif

#include "gfn_parity_oriented.cuh"
#include "gfn_parity_dither_ntt.h"

namespace folded_transform {
using parity_oriented::U;
using parity_oriented::S;
using parity_oriented::W;
using parity_oriented::Root;
using parity_oriented::primes;
constexpr int fields = 11;
constexpr int size = parity_oriented::n;
constexpr int length = size/8;
constexpr int words = fields*size;
// Additional inverse roots for the first two levels of each local run.
constexpr int padding = 10;
constexpr int deep = 131072;
constexpr int short_inverse = 3*(2+32+512+8192)+padding;
constexpr int pitch = length+short_inverse;
// Each run for B has two single-root and seven double-root planes.
// Keep q, the base-one root, and the deep tables at their old byte offsets.
constexpr int root_rows = 2+32+512+8192;
struct alignas(16) RootTwin {
    Root a, b;
};
static_assert(sizeof(RootTwin)==16 && sizeof(Root)==8);
constexpr int single_capacity = deep+short_inverse-14*root_rows;
static_assert(single_capacity>=2+2*root_rows && single_capacity%4==0);
struct Bank {
    Root first[single_capacity];
    RootTwin twins[7*root_rows];
    S tail[2*deep];
    S back[deep];
};
static_assert(sizeof(Bank)==2831232);
static_assert((pitch*sizeof(Root))%128 == 0);


struct Compact {
    Root first[70];
    RootTwin twins[238];
};
static_assert(sizeof(Compact)==4368 && alignof(Compact)==16);
static_assert(offsetof(Bank,twins)==279712 && offsetof(Compact,twins)==560);

// Two warps cover first, eight cover twins. The source spans are disjoint.
PAIR_INLINE void copy_vector(Compact& dst, const Bank& src, int lane) {
    if (lane<35) {
        dst.first[2*lane] = src.first[2*lane];
        dst.first[2*lane+1] = src.first[2*lane+1];
    } else if (lane>=64 && lane<64+238) {
        dst.twins[lane-64] = src.twins[lane-64];
    }
}

namespace detail {
#if defined(__CUDACC__) || defined(__CUDA__)
__host__ __device__
#endif
inline constexpr int inverse_start(int base) {
    // The earlier runs have 3*(2 + 32 + ... + base/16) inverse entries.
    return length+(base-2)/5+(base>2 ? padding : 0);
}


constexpr int unit_slot = 2+2*root_rows;
static_assert(unit_slot < single_capacity);
// For wrapping weights the two members are high and signed low limbs of
// round(R^2*w/q). The input is the ordinary signed root and round(R*w/q).
inline Root wrapping_root(Root w, U q) {
    using parity_oriented::I;
    const I residual = (I(1)<<32)*w.value-I(q)*w.quotient;
    const W magnitude = W(residual < 0 ? -residual : residual);
    const S low = S(((magnitude<<32)+q/2)/q);
    return {w.quotient,residual < 0 ? -low : low};
}

inline void make_roots(Bank* bank, U q) {
    std::vector<Root> out(pitch);
    using parity_ntt::detail::power;
    const U root = parity_ntt::detail::root_of_order(2*length,q);
    std::vector<U> powers(length);
    out[0] = {S(q),-S(q)};
    powers[0] = 1;
    int base = 1;
    for (int span=1; span<length; span*=2) {
        const W factor = power(root,length/(2*span),q);
        for (int j=0; j<span; ++j) powers[span+j] = U(factor*powers[j]%q);
        if (span == 2 || span == 16*base) base = span;
        const int width = span/base;
        for (int j=0; j<span; ++j) {
            const int slot = span+(j%width)*base+j/width;
            const U w = powers[span+j];
            if (base>1 && width<=2) {
                const U reciprocal = q-powers[2*span-1-j];
                out[slot] = parity_oriented::encode((j&2) ? reciprocal : w,q);
                const int reverse = inverse_start(base)+slot-base;
                if (base<deep) out[reverse] = parity_oriented::encode((j&1) ? w : reciprocal,q);
            } else {
                out[slot] = parity_oriented::encode(w,q);
            }
        }
    }
    bank->first[0] = out[0];
    bank->first[1] = out[1];
    bank->first[unit_slot] = wrapping_root(parity_oriented::encode(1,q),q);
    for (int b=2; b<deep; b*=16) {
        const int prior = (b-2)/15;
        for (int i=0; i<b; ++i) {
            const Root* f = out.data()+b+i;
            const Root* r = out.data()+inverse_start(b)+i;
            bank->first[2+2*prior+i] = f[0];
            bank->first[2+2*prior+b+i] = r[0];
            RootTwin* twin = bank->twins+7*prior+i;
            twin[0] = {f[b], f[2*b]};
            twin[b] = {r[b], r[2*b]};
            // Depth two uses groups (0,1) or (3,1), duplicating group 1.
            twin[2*b] = {f[3*b], f[4*b]};
            twin[3*b] = {f[6*b], f[4*b]};
            // Depth three uses (0,4) or (3,7) and always (1,5).
            twin[4*b] = {f[7*b], f[11*b]};
            twin[5*b] = {f[10*b], f[14*b]};
            twin[6*b] = {f[8*b], f[12*b]};
        }
    }

    for (int i=0; i<deep; ++i) {
        bank->tail[i] = wrapping_root(out[deep+i],q).quotient;
        bank->tail[deep+i] = parity_oriented::encode(powers[deep+i],q).quotient;
        const U inverse = q-powers[2*deep-1-i];
        bank->back[i] = parity_oriented::encode(inverse,q).quotient;
    }

}

template<int Base, bool Back=false>
PAIR_INLINE Root load(const Bank* table, int index, S q) {
    static_assert(Base==deep);
    const S t = Back ? table->back[index-deep] : table->tail[index-deep];
    return {parity_oriented::rounded_high(t,q),t};
}

template<int Count>
struct LayerRoots {
    Root group[Count];
};

template<bool Inverse, int Base, int Depth, class Roots>
PAIR_INLINE LayerRoots<(1<<Depth)> layer_roots(const Roots* table, int start) {
    static_assert(Base==1 || Base==2 || Base==32 || Base==512 || Base==8192);
    if constexpr (Base==1) {
        static_assert(Depth==0);
        return {{table->first[1]}};
    } else {
        constexpr int prior = (Base-2)/15;
        const int i = start-Base;
        if constexpr (Depth==0) {
            constexpr int plane = 2+2*prior+(Inverse ? Base : 0);
            return {{table->first[plane+i]}};
        } else {
            constexpr int plane = 7*prior+(2*(Depth-1)+int(Inverse))*Base;
            const RootTwin normal = table->twins[plane+i];
            if constexpr (Depth==1) {
                return {{normal.a, normal.b}};
            } else {
                const int j = Base-1-i;
                const RootTwin mirror = table->twins[plane+j];
                if constexpr (Depth==2) {
                    if constexpr (Inverse) return {{mirror.a, normal.b, mirror.b, normal.a}};
                    return {{normal.a, normal.b, mirror.b, mirror.a}};
                } else {
                    static_assert(Depth==3);
                    constexpr int common = 7*prior+6*Base;
                    const RootTwin shared = table->twins[common+i];
                    const RootTwin reflected = table->twins[common+j];
                    if constexpr (Inverse) {
                        return {{mirror.b, shared.a, reflected.b, normal.a,
                                 mirror.a, shared.b, reflected.a, normal.b}};
                    }
                    return {{normal.a, shared.a, reflected.b, mirror.b,
                             normal.b, shared.b, reflected.a, mirror.a}};
                }
            }
        }
    }
}

// For a run beginning at t = start-Base, pre-exchange the halves if
// t&2, and both quarter pairs if t&1. At inverse exit only t&1 remains.
PAIR_INLINE int forward_mask(int t) { return (t&3)*4; }
PAIR_INLINE int inverse_mask(int t) { return (t&1)*8; }


PAIR_INLINE S fold(S a, S nq) {
    return S(U(a)+U(a>>30)*U(nq));
}

PAIR_INLINE S floor_times(S b, Root root, S q) {
    const S h = parity_oriented::high(b,root.quotient);
    return S(U(b)*U(root.value)-U(h)*U(q));
}


PAIR_INLINE void split(S& a, S& b, Root root, S q, S nq, bool reverse, bool skip) {
    const S input = reverse ? b : a;
    const S other = reverse ? a : b;
    if (skip) {
        const S h = parity_oriented::rounded_high(other,root.quotient);
        const U partial = U(input)+U(other)*U(root.value);
        // Fold the sign into the product addend. Keep the original rounding.
        const U sum = reverse ? U(h)*U(q)-partial : partial+U(h)*U(nq);
        const U delta = U(input)+U(input)+(reverse ? sum : 0u-sum);
        a = S(reverse ? delta : sum);
        b = S(reverse ? sum : delta);
        return;
    }
    if (reverse) {
        const U x = U(fold(input,nq));
        const S h = parity_oriented::high(other,root.quotient);
        const U partial = U(other)*U(root.value);
        const U z = U(h)*U(q)-partial;  // -y after the original floor.
        a = S(x+z);
        b = S(U(q)-x+z);
        return;
    }
    const S x = fold(input,nq);
    const S y = floor_times(other,root,q);
    a = (x-q)+y;
    b = x-y;
}

template<bool Last>
PAIR_INLINE void join(S& a, S& b, Root root, S q, S nq, bool swap,
                      bool direct, bool skip, bool biased) {
    // Only the biased inputs require subtracting q. Narrow after the subtraction.
    const S sum = biased ? S(U(a)+U(b)-U(q)) : a+b;
    const S delta = direct || swap ? a-b : b-a;
    const S plain = Last ? S(U(sum)+U(((sum>>29)+1)>>1)*U(nq)) : (skip ? sum : fold(sum,nq));
    const S weighted = Last || skip ? parity_oriented::times(delta,root,q) : floor_times(delta,root,q);
    a = swap ? weighted : plain;
    b = swap ? plain : weighted;
}


PAIR_INLINE S encode_product(S y, Root w) {
    return S(U(y)*U(w.value)+U(parity_oriented::rounded_high(y,w.quotient)));
}

PAIR_INLINE Root expand_weight(S t, S nq, Root unit) {
    const S residue = S(U(t)*U(nq));
    return {t,encode_product(residue,unit)};
}


PAIR_INLINE S decode_word(S x, S q) {
    const S decoded = parity_oriented::rounded_high(x,q);
#if defined(__CUDA_ARCH__)
    S result;
    asm("mov.b32 %0, %1;" : "=r"(result) : "r"(decoded));
    return result;
#else
    return decoded;
#endif
}

PAIR_INLINE void wrapping_pair(S& a, S& b, Root unit, Root weight, S q) {
    const U x = U(encode_product(a,unit));
    const U y = U(encode_product(b,weight));
    a = decode_word(S(x+y),q);
    b = decode_word(S(x-y),q);
}
PAIR_INLINE S half_fold(S x, S nq) {
    return S(U(x)+U((x+(1<<29))>>30)*U(nq));
}

template<bool Negative>
PAIR_INLINE void dot8(const S* v, Root w, S q, parity_oriented::I* raw) {
    using parity_oriented::I;
    const S x0 = v[0];
    const S x1 = v[1];
    const S x2 = v[2];
    const S x3 = v[3];
    const S x4 = v[4];
    const S x5 = v[5];
    const S x6 = v[6];
    const S x7 = v[7];
    const S z4 = parity_oriented::times(Negative ? -x4 : x4,w,q);
    const S z5 = parity_oriented::times(Negative ? -x5 : x5,w,q);
    const S z6 = parity_oriented::times(Negative ? -x6 : x6,w,q);
    const S z7 = parity_oriented::times(Negative ? -x7 : x7,w,q);
    raw[0] = (Negative ? raw[0] : 0) + I(x0)*x0 + I(2*x1)*z7 + I(2*x2)*z6 + I(2*x3)*z5 + I(x4)*z4;
    raw[1] = (Negative ? raw[1] : 0) + I(2*x0)*x1 + I(2*x2)*z7 + I(2*x3)*z6 + I(2*x4)*z5;
    raw[2] = (Negative ? raw[2] : 0) + I(2*x0)*x2 + I(x1)*x1 + I(2*x3)*z7 + I(2*x4)*z6 + I(x5)*z5;
    raw[3] = (Negative ? raw[3] : 0) + I(2*x0)*x3 + I(2*x1)*x2 + I(2*x4)*z7 + I(2*x5)*z6;
    raw[4] = (Negative ? raw[4] : 0) + I(2*x0)*x4 + I(2*x1)*x3 + I(x2)*x2 + I(2*x5)*z7 + I(x6)*z6;
    raw[5] = (Negative ? raw[5] : 0) + I(2*x0)*x5 + I(2*x1)*x4 + I(2*x2)*x3 + I(2*x6)*z7;
    raw[6] = (Negative ? raw[6] : 0) + I(2*x0)*x6 + I(2*x1)*x5 + I(2*x2)*x4 + I(x3)*x3 + I(x7)*z7;
    raw[7] = (Negative ? raw[7] : 0) + I(2*x0)*x7 + I(2*x1)*x6 + I(2*x2)*x5 + I(2*x3)*x4;
}

PAIR_INLINE void terminal(S* x, S q, const Bank* table, int start) {
    using parity_oriented::I;
    const Root w = load<deep>(table,start+deep,q);
    const Root inverse = load<deep,true>(table,start,q);
    I positive[8], other[8];
    dot8<false>(x,w,q,positive);
    #pragma unroll
    for (int i=0; i<8; ++i) other[i] = positive[i];
    dot8<true>(x+8,w,q,other);
    #pragma unroll
    for (int i=0; i<8; ++i) {
        const I sum = other[i];
        const I difference = 2*positive[i]-sum;
        x[i] = fold(parity_oriented::finish(sum,q),-q);
        x[i+8] = floor_times(parity_oriented::finish(difference,q),inverse,q);
    }
}
PAIR_INLINE int column_lane(int lane) {
    return (lane & 239) | ((lane & 16) << 4) | ((lane & 256) >> 4);
}



struct ColumnWords {
    S r0,r1,r2,r3,r4,r5,r6,r7;
    S r8,r9,r10,r11,r12,r13,r14,r15;
};

template<bool Inverse, int Base, int Depth, int Group, class Roots>
PAIR_INLINE void column_pair(S& a, S& b, S q, const Roots* table, Root w) {
    constexpr bool direct = Base>1 && Depth<2;
    constexpr bool swap = Depth>0 && (Group&1);
    constexpr bool reverse = (Group&2)!=0;
    constexpr bool skip_forward = Base==1 || (Depth&1);
    constexpr bool skip_inverse = Base!=1 && !(Depth&1);
    constexpr bool biased = skip_inverse || (Base==8192 && Depth==3);
    const S nq = table->first[0].quotient;
    if constexpr (Inverse) join<Base==1>(a,b,w,q,nq,swap,direct,skip_inverse,biased);
    else split(a,b,w,q,nq,!direct && reverse,skip_forward);
}

template<bool Inverse, int Base, class Roots>
PAIR_INLINE ColumnWords layer0(ColumnWords x, S q, const Roots* w, int start) {
    const auto roots = layer_roots<Inverse,Base,0>(w,start);
    column_pair<Inverse,Base,0,0>(x.r0,x.r8,q,w,roots.group[0]);
    column_pair<Inverse,Base,0,0>(x.r1,x.r9,q,w,roots.group[0]);
    column_pair<Inverse,Base,0,0>(x.r2,x.r10,q,w,roots.group[0]);
    column_pair<Inverse,Base,0,0>(x.r3,x.r11,q,w,roots.group[0]);
    column_pair<Inverse,Base,0,0>(x.r4,x.r12,q,w,roots.group[0]);
    column_pair<Inverse,Base,0,0>(x.r5,x.r13,q,w,roots.group[0]);
    column_pair<Inverse,Base,0,0>(x.r6,x.r14,q,w,roots.group[0]);
    column_pair<Inverse,Base,0,0>(x.r7,x.r15,q,w,roots.group[0]);
    return x;
}

template<bool Inverse, int Base, class Roots>
PAIR_INLINE ColumnWords layer1(ColumnWords x, S q, const Roots* w, int start) {
    const auto roots = layer_roots<Inverse,Base,1>(w,start);
    column_pair<Inverse,Base,1,0>(x.r0,x.r4,q,w,roots.group[0]);
    column_pair<Inverse,Base,1,0>(x.r1,x.r5,q,w,roots.group[0]);
    column_pair<Inverse,Base,1,0>(x.r2,x.r6,q,w,roots.group[0]);
    column_pair<Inverse,Base,1,0>(x.r3,x.r7,q,w,roots.group[0]);
    column_pair<Inverse,Base,1,1>(x.r8,x.r12,q,w,roots.group[1]);
    column_pair<Inverse,Base,1,1>(x.r9,x.r13,q,w,roots.group[1]);
    column_pair<Inverse,Base,1,1>(x.r10,x.r14,q,w,roots.group[1]);
    column_pair<Inverse,Base,1,1>(x.r11,x.r15,q,w,roots.group[1]);
    return x;
}

template<bool Inverse, int Base, class Roots>
PAIR_INLINE ColumnWords layer2(ColumnWords x, S q, const Roots* w, int start) {
    const auto roots = layer_roots<Inverse,Base,2>(w,start);
    column_pair<Inverse,Base,2,0>(x.r0,x.r2,q,w,roots.group[0]);
    column_pair<Inverse,Base,2,0>(x.r1,x.r3,q,w,roots.group[0]);
    column_pair<Inverse,Base,2,1>(x.r4,x.r6,q,w,roots.group[1]);
    column_pair<Inverse,Base,2,1>(x.r5,x.r7,q,w,roots.group[1]);
    column_pair<Inverse,Base,2,2>(x.r8,x.r10,q,w,roots.group[2]);
    column_pair<Inverse,Base,2,2>(x.r9,x.r11,q,w,roots.group[2]);
    column_pair<Inverse,Base,2,3>(x.r12,x.r14,q,w,roots.group[3]);
    column_pair<Inverse,Base,2,3>(x.r13,x.r15,q,w,roots.group[3]);
    return x;
}

template<bool Inverse, int Base, class Roots>
PAIR_INLINE ColumnWords layer3(ColumnWords x, S q, const Roots* w, int start) {
    const auto roots = layer_roots<Inverse,Base,3>(w,start);
    column_pair<Inverse,Base,3,0>(x.r0,x.r1,q,w,roots.group[0]);
    column_pair<Inverse,Base,3,1>(x.r2,x.r3,q,w,roots.group[1]);
    column_pair<Inverse,Base,3,2>(x.r4,x.r5,q,w,roots.group[2]);
    column_pair<Inverse,Base,3,3>(x.r6,x.r7,q,w,roots.group[3]);
    column_pair<Inverse,Base,3,4>(x.r8,x.r9,q,w,roots.group[4]);
    column_pair<Inverse,Base,3,5>(x.r10,x.r11,q,w,roots.group[5]);
    column_pair<Inverse,Base,3,6>(x.r12,x.r13,q,w,roots.group[6]);
    column_pair<Inverse,Base,3,7>(x.r14,x.r15,q,w,roots.group[7]);
    return x;
}

PAIR_INLINE U add_weighted(U plain, S delta, Root root, S nq) {
    const S h = parity_oriented::rounded_high(delta,root.quotient);
    const U partial = plain+U(delta)*U(root.value);
    return partial+U(h)*U(nq);
}

template<bool Swap>
PAIR_INLINE void cross_inverse(S& a, S& b, S& c, S& d, S q, S nq,
                               Root even, Root odd, Root parent) {
    // Layer two sends (P0,W0) and (W1,P1) to the two layer-one joins.
    const U p0 = U(a)+U(b)-U(q);
    const U p1 = U(c)+U(d)-U(q);
    const U sum0 = add_weighted(p0,S(U(c)-U(d)),odd,nq);
    const U sum1 = add_weighted(p1,S(U(b)-U(a)),even,nq);
    const S delta0 = S(p0+p0-sum0);
    const S delta1 = S(sum1-p1-p1);
    const S plain0 = fold(S(sum0),nq);
    const S plain1 = fold(S(sum1),nq);
    const S weighted0 = floor_times(delta0,parent,q);
    const S weighted1 = floor_times(delta1,parent,q);
    a = Swap ? weighted0 : plain0;
    b = Swap ? weighted1 : plain1;
    c = Swap ? plain0 : weighted0;
    d = Swap ? plain1 : weighted1;
}

template<int Base, class Roots>
PAIR_INLINE ColumnWords layer21(ColumnWords x, S q, const Roots* w, int start) {
    const S nq = w->first[0].quotient;
    const auto child = layer_roots<true,Base,2>(w,start);
    const auto parent = layer_roots<true,Base,1>(w,start);
    cross_inverse<false>(x.r0,x.r2,x.r4,x.r6,q,nq,child.group[0],child.group[1],parent.group[0]);
    cross_inverse<false>(x.r1,x.r3,x.r5,x.r7,q,nq,child.group[0],child.group[1],parent.group[0]);
    cross_inverse<true>(x.r8,x.r10,x.r12,x.r14,q,nq,child.group[2],child.group[3],parent.group[1]);
    cross_inverse<true>(x.r9,x.r11,x.r13,x.r15,q,nq,child.group[2],child.group[3],parent.group[1]);
    return x;
}

template<bool Inverse, int Levels, int Base, class Roots>
PAIR_INLINE ColumnWords column_run(ColumnWords x, S q, const Roots* w, int start) {
    static_assert(Levels==1 || Levels==4);
    if constexpr (Levels==4 && Inverse) {
        x = layer3<Inverse,Base>(x,q,w,start);
        x = layer21<Base>(x,q,w,start);
    }
    x = layer0<Inverse,Base>(x,q,w,start);
    if constexpr (Levels==4 && !Inverse) {
        x = layer1<Inverse,Base>(x,q,w,start);
        x = layer2<Inverse,Base>(x,q,w,start);
        x = layer3<Inverse,Base>(x,q,w,start);
    }
    return x;
}

template<bool Inverse, int Levels, int Base>
PAIR_INLINE void run(S* x, S q, const Bank* table, int start) {
    if constexpr (Levels==1) {
        static_assert(!Inverse && Base==131072);
        const Root unit = table->first[unit_slot];
        S natural = table->tail[start];
        S reciprocal = table->back[start-deep];
#if defined(__CUDA_ARCH__)
        asm("mov.b32 %0, %0;" : "+r"(natural));
        asm("mov.b32 %0, %0;" : "+r"(reciprocal));
#endif
        const S t = (start&2) ? reciprocal : natural;
        const Root w{t,table->tail[start-deep]};
        wrapping_pair(x[0],x[8],unit,w,q);
        wrapping_pair(x[1],x[9],unit,w,q);
        wrapping_pair(x[2],x[10],unit,w,q);
        wrapping_pair(x[3],x[11],unit,w,q);
        wrapping_pair(x[4],x[12],unit,w,q);
        wrapping_pair(x[5],x[13],unit,w,q);
        wrapping_pair(x[6],x[14],unit,w,q);
        wrapping_pair(x[7],x[15],unit,w,q);
    } else {
        static_assert(Levels==4 && (Base==512 || Base==8192));
        const ColumnWords words{x[0], x[1], x[2], x[3], x[4], x[5], x[6], x[7], x[8], x[9], x[10], x[11], x[12], x[13], x[14], x[15]};
        const auto result = column_run<Inverse,4,Base>(words,q,table,start);
        x[0] = result.r0;
        x[1] = result.r1;
        x[2] = result.r2;
        x[3] = result.r3;
        x[4] = result.r4;
        x[5] = result.r5;
        x[6] = result.r6;
        x[7] = result.r7;
        x[8] = result.r8;
        x[9] = result.r9;
        x[10] = result.r10;
        x[11] = result.r11;
        x[12] = result.r12;
        x[13] = result.r13;
        x[14] = result.r14;
        x[15] = result.r15;
    }
}

template<bool Inverse>
PAIR_INLINE ColumnWords exchange(ColumnWords x, int lane
#if !defined(__CUDACC__) && !defined(__CUDA__)
                                , ColumnWords partner
#endif
) {
    const bool upper = lane & 16;
    ColumnWords y;
    if constexpr (!Inverse) {
#if defined(__CUDACC__) || defined(__CUDA__)
        const S in0 = __shfl_xor_sync(0xffffffffu,upper ? x.r0 : x.r10,16);
#else
        const S in0 = upper ? partner.r10 : partner.r0;
#endif
        y.r0 = upper ? in0 : x.r0;
        y.r1 = upper ? x.r10 : in0;
#if defined(__CUDACC__) || defined(__CUDA__)
        const S in1 = __shfl_xor_sync(0xffffffffu,upper ? x.r1 : x.r11,16);
#else
        const S in1 = upper ? partner.r11 : partner.r1;
#endif
        y.r2 = upper ? in1 : x.r1;
        y.r3 = upper ? x.r11 : in1;
#if defined(__CUDACC__) || defined(__CUDA__)
        const S in2 = __shfl_xor_sync(0xffffffffu,upper ? x.r2 : x.r8,16);
#else
        const S in2 = upper ? partner.r8 : partner.r2;
#endif
        y.r4 = upper ? in2 : x.r2;
        y.r5 = upper ? x.r8 : in2;
#if defined(__CUDACC__) || defined(__CUDA__)
        const S in3 = __shfl_xor_sync(0xffffffffu,upper ? x.r3 : x.r9,16);
#else
        const S in3 = upper ? partner.r9 : partner.r3;
#endif
        y.r6 = upper ? in3 : x.r3;
        y.r7 = upper ? x.r9 : in3;
#if defined(__CUDACC__) || defined(__CUDA__)
        const S in4 = __shfl_xor_sync(0xffffffffu,upper ? x.r4 : x.r14,16);
#else
        const S in4 = upper ? partner.r14 : partner.r4;
#endif
        y.r8 = upper ? in4 : x.r4;
        y.r9 = upper ? x.r14 : in4;
#if defined(__CUDACC__) || defined(__CUDA__)
        const S in5 = __shfl_xor_sync(0xffffffffu,upper ? x.r5 : x.r15,16);
#else
        const S in5 = upper ? partner.r15 : partner.r5;
#endif
        y.r10 = upper ? in5 : x.r5;
        y.r11 = upper ? x.r15 : in5;
#if defined(__CUDACC__) || defined(__CUDA__)
        const S in6 = __shfl_xor_sync(0xffffffffu,upper ? x.r6 : x.r12,16);
#else
        const S in6 = upper ? partner.r12 : partner.r6;
#endif
        y.r12 = upper ? in6 : x.r6;
        y.r13 = upper ? x.r12 : in6;
#if defined(__CUDACC__) || defined(__CUDA__)
        const S in7 = __shfl_xor_sync(0xffffffffu,upper ? x.r7 : x.r13,16);
#else
        const S in7 = upper ? partner.r13 : partner.r7;
#endif
        y.r14 = upper ? in7 : x.r7;
        y.r15 = upper ? x.r13 : in7;
    } else {
#if defined(__CUDACC__) || defined(__CUDA__)
        const S in0 = __shfl_xor_sync(0xffffffffu,upper ? x.r0 : x.r1,16);
#else
        const S in0 = upper ? partner.r1 : partner.r0;
#endif
        y.r0 = upper ? in0 : x.r0;
        y.r12 = upper ? x.r1 : in0;
#if defined(__CUDACC__) || defined(__CUDA__)
        const S in1 = __shfl_xor_sync(0xffffffffu,upper ? x.r2 : x.r3,16);
#else
        const S in1 = upper ? partner.r3 : partner.r2;
#endif
        y.r1 = upper ? in1 : x.r2;
        y.r13 = upper ? x.r3 : in1;
#if defined(__CUDACC__) || defined(__CUDA__)
        const S in2 = __shfl_xor_sync(0xffffffffu,upper ? x.r4 : x.r5,16);
#else
        const S in2 = upper ? partner.r5 : partner.r4;
#endif
        y.r2 = upper ? in2 : x.r4;
        y.r14 = upper ? x.r5 : in2;
#if defined(__CUDACC__) || defined(__CUDA__)
        const S in3 = __shfl_xor_sync(0xffffffffu,upper ? x.r6 : x.r7,16);
#else
        const S in3 = upper ? partner.r7 : partner.r6;
#endif
        y.r3 = upper ? in3 : x.r6;
        y.r15 = upper ? x.r7 : in3;
#if defined(__CUDACC__) || defined(__CUDA__)
        const S in4 = __shfl_xor_sync(0xffffffffu,upper ? x.r8 : x.r9,16);
#else
        const S in4 = upper ? partner.r9 : partner.r8;
#endif
        y.r4 = upper ? in4 : x.r8;
        y.r8 = upper ? x.r9 : in4;
#if defined(__CUDACC__) || defined(__CUDA__)
        const S in5 = __shfl_xor_sync(0xffffffffu,upper ? x.r10 : x.r11,16);
#else
        const S in5 = upper ? partner.r11 : partner.r10;
#endif
        y.r5 = upper ? in5 : x.r10;
        y.r9 = upper ? x.r11 : in5;
#if defined(__CUDACC__) || defined(__CUDA__)
        const S in6 = __shfl_xor_sync(0xffffffffu,upper ? x.r12 : x.r13,16);
#else
        const S in6 = upper ? partner.r13 : partner.r12;
#endif
        y.r6 = upper ? in6 : x.r12;
        y.r10 = upper ? x.r13 : in6;
#if defined(__CUDACC__) || defined(__CUDA__)
        const S in7 = __shfl_xor_sync(0xffffffffu,upper ? x.r14 : x.r15,16);
#else
        const S in7 = upper ? partner.r15 : partner.r14;
#endif
        y.r7 = upper ? in7 : x.r14;
        y.r11 = upper ? x.r15 : in7;
    }
    return y;
}

template<int Stride>
PAIR_INLINE int slot(int lane, int digit) {
    const int raw = (16*(lane/Stride)+digit)*Stride+lane%Stride;
    return raw^(raw>>4);
}

PAIR_INLINE int physical_row(int block) {
    return (block>>1)^((block&1) ? 511 : 0);
}

PAIR_INLINE int row_start(int physical) {
    return 512+(physical%32)*16+physical/32;
}


struct alignas(16) TileWord {
    S v[4];
};
static_assert(sizeof(TileWord)==16 && alignof(TileWord)==16);

// At stride 256 each warp spans four consecutive logical rows by
// exchanging lane bits 3 and 5. The low three sector bits stay fixed.
PAIR_INLINE int outer_lane(int lane) {
    return (lane & 215) | ((lane & 8)<<2) | ((lane & 32)>>2);
}


// Each row has sixteen live vectors and one pad vector. The pad shifts
// consecutive rows by exactly one four-bank group.
struct ScalarSlot {
    int group, cell;
};

template<int Stride>
PAIR_INLINE ScalarSlot scalar_slot(int lane, int i, int mask) {
    static_assert(Stride==256 || Stride==1);
    if constexpr (Stride==256) {
        const int logical = outer_lane(lane);
        return {17*(logical>>6)+(logical&15)+68*(i^mask),(logical>>4)&3};
    }
    return {17*(lane>>2)+(i^mask),lane&3};
}

PAIR_INLINE int vector_slot(int lane, int i, int mask) {
    return 68*(lane>>4)+17*((i^mask)>>2)+(lane&15);
}

template<int Stride>
PAIR_INLINE void store_middle(const S* x, TileWord* scratch, int lane, int mask) {
    if constexpr (Stride==16) {
        #pragma unroll
        for (int i=0; i<16; i+=4) {
            const TileWord words{{x[i],x[i+1],x[i+2],x[i+3]}};
            scratch[vector_slot(lane,i,mask)] = words;
        }
    } else {
        #pragma unroll
        for (int i=0; i<16; ++i) {
            const auto addr = scalar_slot<Stride>(lane,i,mask);
            scratch[addr.group].v[addr.cell] = x[i];
        }
    }
}

template<int Stride>
PAIR_INLINE void load_middle(S* x, const TileWord* scratch, int lane, int mask) {
    if constexpr (Stride==16) {
        #pragma unroll
        for (int i=0; i<16; i+=4) {
            const TileWord words = scratch[vector_slot(lane,i,mask)];
            x[i] = words.v[0];
            x[i+1] = words.v[1];
            x[i+2] = words.v[2];
            x[i+3] = words.v[3];
        }
    } else {
        #pragma unroll
        for (int i=0; i<16; ++i) {
            const auto addr = scalar_slot<Stride>(lane,i,mask);
            x[i] = scratch[addr.group].v[addr.cell];
        }
    }
}

template<int Stride>
PAIR_INLINE int column_slot(int logical, int mask) {
    // Both strides have bit 12 set exactly when logical lane bit 8 is set.
    return slot<Stride>(logical,mask)^((logical>>4)&16);
}

template<bool Before, bool Inverse, bool Held, class Roots>
PAIR_INLINE void column_phase(U* dst, const U* src, const Roots* table, S q, S* scratch, int lane
#if !defined(__CUDACC__) && !defined(__CUDA__)
                              , ColumnWords* sent, bool capture
#endif
                              ) {
    static_assert(Inverse || !Held);
    constexpr int input_pitch = 32;
    constexpr int output_pitch = 32;
    const int outer = column_lane(lane);
    const int outside = lane%16+(outer/16)*32;
    const int inside = lane%16+(lane/16)*32;
    const int first = 2+outer/256;
    const int second = 32+lane/16;
    ColumnWords x, y;
    if constexpr (Before) {
        x.r0 = S(src[(Inverse ? inside : outside)+0*32*input_pitch]);
        x.r1 = S(src[(Inverse ? inside : outside)+1*32*input_pitch]);
        x.r2 = S(src[(Inverse ? inside : outside)+2*32*input_pitch]);
        x.r3 = S(src[(Inverse ? inside : outside)+3*32*input_pitch]);
        x.r4 = S(src[(Inverse ? inside : outside)+4*32*input_pitch]);
        x.r5 = S(src[(Inverse ? inside : outside)+5*32*input_pitch]);
        x.r6 = S(src[(Inverse ? inside : outside)+6*32*input_pitch]);
        x.r7 = S(src[(Inverse ? inside : outside)+7*32*input_pitch]);
        x.r8 = S(src[(Inverse ? inside : outside)+8*32*input_pitch]);
        x.r9 = S(src[(Inverse ? inside : outside)+9*32*input_pitch]);
        x.r10 = S(src[(Inverse ? inside : outside)+10*32*input_pitch]);
        x.r11 = S(src[(Inverse ? inside : outside)+11*32*input_pitch]);
        x.r12 = S(src[(Inverse ? inside : outside)+12*32*input_pitch]);
        x.r13 = S(src[(Inverse ? inside : outside)+13*32*input_pitch]);
        x.r14 = S(src[(Inverse ? inside : outside)+14*32*input_pitch]);
        x.r15 = S(src[(Inverse ? inside : outside)+15*32*input_pitch]);
    }
    if constexpr (!Inverse) {
        if constexpr (Before) {
            x = column_run<false,1,1>(x,q,table,1);
#if defined(__CUDACC__) || defined(__CUDA__)
            y = exchange<false>(x,lane);
#else
            if (capture) {
                sent[lane] = x;
                return;
            }
            y = exchange<false>(x,lane,sent[lane^16]);
#endif
            y = column_run<false,4,2>(y,q,table,first);
            const int store = column_slot<256>(outer,0);
            scratch[store^slot<256>(0,0)] = y.r0;
            scratch[store^slot<256>(0,1)] = y.r1;
            scratch[store^slot<256>(0,2)] = y.r2;
            scratch[store^slot<256>(0,3)] = y.r3;
            scratch[store^slot<256>(0,4)] = y.r4;
            scratch[store^slot<256>(0,5)] = y.r5;
            scratch[store^slot<256>(0,6)] = y.r6;
            scratch[store^slot<256>(0,7)] = y.r7;
            scratch[store^slot<256>(0,8)] = y.r8;
            scratch[store^slot<256>(0,9)] = y.r9;
            scratch[store^slot<256>(0,10)] = y.r10;
            scratch[store^slot<256>(0,11)] = y.r11;
            scratch[store^slot<256>(0,12)] = y.r12;
            scratch[store^slot<256>(0,13)] = y.r13;
            scratch[store^slot<256>(0,14)] = y.r14;
            scratch[store^slot<256>(0,15)] = y.r15;
        } else {
            const int load = column_slot<16>(lane,forward_mask(second));
            x.r0 = scratch[load^slot<16>(0,0)];
            x.r1 = scratch[load^slot<16>(0,1)];
            x.r2 = scratch[load^slot<16>(0,2)];
            x.r3 = scratch[load^slot<16>(0,3)];
            x.r4 = scratch[load^slot<16>(0,4)];
            x.r5 = scratch[load^slot<16>(0,5)];
            x.r6 = scratch[load^slot<16>(0,6)];
            x.r7 = scratch[load^slot<16>(0,7)];
            x.r8 = scratch[load^slot<16>(0,8)];
            x.r9 = scratch[load^slot<16>(0,9)];
            x.r10 = scratch[load^slot<16>(0,10)];
            x.r11 = scratch[load^slot<16>(0,11)];
            x.r12 = scratch[load^slot<16>(0,12)];
            x.r13 = scratch[load^slot<16>(0,13)];
            x.r14 = scratch[load^slot<16>(0,14)];
            x.r15 = scratch[load^slot<16>(0,15)];
            x = column_run<false,4,32>(x,q,table,second);
        }
    } else {
        if constexpr (Before) {
            x = column_run<true,4,32>(x,q,table,second);
            const int store = column_slot<16>(lane,inverse_mask(second));
            scratch[store^slot<16>(0,0)] = x.r0;
            scratch[store^slot<16>(0,1)] = x.r1;
            scratch[store^slot<16>(0,2)] = x.r2;
            scratch[store^slot<16>(0,3)] = x.r3;
            scratch[store^slot<16>(0,4)] = x.r4;
            scratch[store^slot<16>(0,5)] = x.r5;
            scratch[store^slot<16>(0,6)] = x.r6;
            scratch[store^slot<16>(0,7)] = x.r7;
            scratch[store^slot<16>(0,8)] = x.r8;
            scratch[store^slot<16>(0,9)] = x.r9;
            scratch[store^slot<16>(0,10)] = x.r10;
            scratch[store^slot<16>(0,11)] = x.r11;
            scratch[store^slot<16>(0,12)] = x.r12;
            scratch[store^slot<16>(0,13)] = x.r13;
            scratch[store^slot<16>(0,14)] = x.r14;
            scratch[store^slot<16>(0,15)] = x.r15;
        } else {
            const int load = column_slot<256>(outer,0);
            y.r0 = scratch[load^slot<256>(0,0)];
            y.r1 = scratch[load^slot<256>(0,1)];
            y.r2 = scratch[load^slot<256>(0,2)];
            y.r3 = scratch[load^slot<256>(0,3)];
            y.r4 = scratch[load^slot<256>(0,4)];
            y.r5 = scratch[load^slot<256>(0,5)];
            y.r6 = scratch[load^slot<256>(0,6)];
            y.r7 = scratch[load^slot<256>(0,7)];
            y.r8 = scratch[load^slot<256>(0,8)];
            y.r9 = scratch[load^slot<256>(0,9)];
            y.r10 = scratch[load^slot<256>(0,10)];
            y.r11 = scratch[load^slot<256>(0,11)];
            y.r12 = scratch[load^slot<256>(0,12)];
            y.r13 = scratch[load^slot<256>(0,13)];
            y.r14 = scratch[load^slot<256>(0,14)];
            y.r15 = scratch[load^slot<256>(0,15)];
            y = column_run<true,4,2>(y,q,table,first);
#if defined(__CUDACC__) || defined(__CUDA__)
            x = exchange<true>(y,lane);
#else
            if (capture) {
                sent[lane] = y;
                return;
            }
            x = exchange<true>(y,lane,sent[lane^16]);
#endif
            x = column_run<true,1,1>(x,q,table,1);
        }
    }
    if constexpr (!Before) {
        dst[(Inverse ? outside : inside)+0*32*output_pitch] = U(x.r0);
        dst[(Inverse ? outside : inside)+1*32*output_pitch] = U(x.r1);
        dst[(Inverse ? outside : inside)+2*32*output_pitch] = U(x.r2);
        dst[(Inverse ? outside : inside)+3*32*output_pitch] = U(x.r3);
        dst[(Inverse ? outside : inside)+4*32*output_pitch] = U(x.r4);
        dst[(Inverse ? outside : inside)+5*32*output_pitch] = U(x.r5);
        dst[(Inverse ? outside : inside)+6*32*output_pitch] = U(x.r6);
        dst[(Inverse ? outside : inside)+7*32*output_pitch] = U(x.r7);
        dst[(Inverse ? outside : inside)+8*32*output_pitch] = U(x.r8);
        dst[(Inverse ? outside : inside)+9*32*output_pitch] = U(x.r9);
        dst[(Inverse ? outside : inside)+10*32*output_pitch] = U(x.r10);
        dst[(Inverse ? outside : inside)+11*32*output_pitch] = U(x.r11);
        dst[(Inverse ? outside : inside)+12*32*output_pitch] = U(x.r12);
        dst[(Inverse ? outside : inside)+13*32*output_pitch] = U(x.r13);
        dst[(Inverse ? outside : inside)+14*32*output_pitch] = U(x.r14);
        dst[(Inverse ? outside : inside)+15*32*output_pitch] = U(x.r15);
    }
}

#if !defined(COLUMN_KERNELS)
template<int From, int To>
PAIR_INLINE void reorder(S* x, TileWord* scratch, int lane, int from_mask, int to_mask) {
    store_middle<From>(x,scratch,lane,from_mask);
    if constexpr (From==1 || To==1) __syncwarp(0xffffffffu);
    else __syncthreads();
    load_middle<To>(x,scratch,lane,to_mask);
}

template<bool Inverse>
__global__ void __launch_bounds__(512,2) columns(U* dst, const U* src, const Bank* roots) {
    __shared__ S scratch[8192];
    const int lane = threadIdx.x;
    const int outer = column_lane(lane);
    const int field = blockIdx.y;
    constexpr int input_pitch = Inverse ? 32 : 4096;
    const int base = ((blockIdx.x/2)*fields+field)*16384+(blockIdx.x%2)*16+lane%16;
    const int outside = Inverse ? base+(outer/16)*32
                                : field*size+blockIdx.x*16+lane%16+(outer/16)*4096;
    const int inside = base+(lane/16)*32;
    const Bank* table = roots+field;
    const S q = table->first[0].value;
    const int first = 2+outer/256;
    const int second = 32+lane/16;
    ColumnWords x, y;
    x.r0 = S(src[(Inverse ? inside : outside)+0*32*input_pitch]);
    x.r1 = S(src[(Inverse ? inside : outside)+1*32*input_pitch]);
    x.r2 = S(src[(Inverse ? inside : outside)+2*32*input_pitch]);
    x.r3 = S(src[(Inverse ? inside : outside)+3*32*input_pitch]);
    x.r4 = S(src[(Inverse ? inside : outside)+4*32*input_pitch]);
    x.r5 = S(src[(Inverse ? inside : outside)+5*32*input_pitch]);
    x.r6 = S(src[(Inverse ? inside : outside)+6*32*input_pitch]);
    x.r7 = S(src[(Inverse ? inside : outside)+7*32*input_pitch]);
    x.r8 = S(src[(Inverse ? inside : outside)+8*32*input_pitch]);
    x.r9 = S(src[(Inverse ? inside : outside)+9*32*input_pitch]);
    x.r10 = S(src[(Inverse ? inside : outside)+10*32*input_pitch]);
    x.r11 = S(src[(Inverse ? inside : outside)+11*32*input_pitch]);
    x.r12 = S(src[(Inverse ? inside : outside)+12*32*input_pitch]);
    x.r13 = S(src[(Inverse ? inside : outside)+13*32*input_pitch]);
    x.r14 = S(src[(Inverse ? inside : outside)+14*32*input_pitch]);
    x.r15 = S(src[(Inverse ? inside : outside)+15*32*input_pitch]);
    if constexpr (!Inverse) {
        x = column_run<false,1,1>(x,q,table,1);
        y = exchange<false>(x,lane);
        y = column_run<false,4,2>(y,q,table,first);
        const int store = column_slot<256>(outer,0);
        const int load = column_slot<16>(lane,forward_mask(second));
        scratch[store^slot<256>(0,0)] = y.r0;
        scratch[store^slot<256>(0,1)] = y.r1;
        scratch[store^slot<256>(0,2)] = y.r2;
        scratch[store^slot<256>(0,3)] = y.r3;
        scratch[store^slot<256>(0,4)] = y.r4;
        scratch[store^slot<256>(0,5)] = y.r5;
        scratch[store^slot<256>(0,6)] = y.r6;
        scratch[store^slot<256>(0,7)] = y.r7;
        scratch[store^slot<256>(0,8)] = y.r8;
        scratch[store^slot<256>(0,9)] = y.r9;
        scratch[store^slot<256>(0,10)] = y.r10;
        scratch[store^slot<256>(0,11)] = y.r11;
        scratch[store^slot<256>(0,12)] = y.r12;
        scratch[store^slot<256>(0,13)] = y.r13;
        scratch[store^slot<256>(0,14)] = y.r14;
        scratch[store^slot<256>(0,15)] = y.r15;
        __syncthreads();
        x.r0 = scratch[load^slot<16>(0,0)];
        x.r1 = scratch[load^slot<16>(0,1)];
        x.r2 = scratch[load^slot<16>(0,2)];
        x.r3 = scratch[load^slot<16>(0,3)];
        x.r4 = scratch[load^slot<16>(0,4)];
        x.r5 = scratch[load^slot<16>(0,5)];
        x.r6 = scratch[load^slot<16>(0,6)];
        x.r7 = scratch[load^slot<16>(0,7)];
        x.r8 = scratch[load^slot<16>(0,8)];
        x.r9 = scratch[load^slot<16>(0,9)];
        x.r10 = scratch[load^slot<16>(0,10)];
        x.r11 = scratch[load^slot<16>(0,11)];
        x.r12 = scratch[load^slot<16>(0,12)];
        x.r13 = scratch[load^slot<16>(0,13)];
        x.r14 = scratch[load^slot<16>(0,14)];
        x.r15 = scratch[load^slot<16>(0,15)];
        x = column_run<false,4,32>(x,q,table,second);
    } else {
        x = column_run<true,4,32>(x,q,table,second);
        const int store = column_slot<16>(lane,inverse_mask(second));
        const int load = column_slot<256>(outer,0);
        scratch[store^slot<16>(0,0)] = x.r0;
        scratch[store^slot<16>(0,1)] = x.r1;
        scratch[store^slot<16>(0,2)] = x.r2;
        scratch[store^slot<16>(0,3)] = x.r3;
        scratch[store^slot<16>(0,4)] = x.r4;
        scratch[store^slot<16>(0,5)] = x.r5;
        scratch[store^slot<16>(0,6)] = x.r6;
        scratch[store^slot<16>(0,7)] = x.r7;
        scratch[store^slot<16>(0,8)] = x.r8;
        scratch[store^slot<16>(0,9)] = x.r9;
        scratch[store^slot<16>(0,10)] = x.r10;
        scratch[store^slot<16>(0,11)] = x.r11;
        scratch[store^slot<16>(0,12)] = x.r12;
        scratch[store^slot<16>(0,13)] = x.r13;
        scratch[store^slot<16>(0,14)] = x.r14;
        scratch[store^slot<16>(0,15)] = x.r15;
        __syncthreads();
        y.r0 = scratch[load^slot<256>(0,0)];
        y.r1 = scratch[load^slot<256>(0,1)];
        y.r2 = scratch[load^slot<256>(0,2)];
        y.r3 = scratch[load^slot<256>(0,3)];
        y.r4 = scratch[load^slot<256>(0,4)];
        y.r5 = scratch[load^slot<256>(0,5)];
        y.r6 = scratch[load^slot<256>(0,6)];
        y.r7 = scratch[load^slot<256>(0,7)];
        y.r8 = scratch[load^slot<256>(0,8)];
        y.r9 = scratch[load^slot<256>(0,9)];
        y.r10 = scratch[load^slot<256>(0,10)];
        y.r11 = scratch[load^slot<256>(0,11)];
        y.r12 = scratch[load^slot<256>(0,12)];
        y.r13 = scratch[load^slot<256>(0,13)];
        y.r14 = scratch[load^slot<256>(0,14)];
        y.r15 = scratch[load^slot<256>(0,15)];
        y = column_run<true,4,2>(y,q,table,first);
        x = exchange<true>(y,lane);
        x = column_run<true,1,1>(x,q,table,1);
    }
    dst[(Inverse ? outside : inside)+0*32*32] = U(x.r0);
    dst[(Inverse ? outside : inside)+1*32*32] = U(x.r1);
    dst[(Inverse ? outside : inside)+2*32*32] = U(x.r2);
    dst[(Inverse ? outside : inside)+3*32*32] = U(x.r3);
    dst[(Inverse ? outside : inside)+4*32*32] = U(x.r4);
    dst[(Inverse ? outside : inside)+5*32*32] = U(x.r5);
    dst[(Inverse ? outside : inside)+6*32*32] = U(x.r6);
    dst[(Inverse ? outside : inside)+7*32*32] = U(x.r7);
    dst[(Inverse ? outside : inside)+8*32*32] = U(x.r8);
    dst[(Inverse ? outside : inside)+9*32*32] = U(x.r9);
    dst[(Inverse ? outside : inside)+10*32*32] = U(x.r10);
    dst[(Inverse ? outside : inside)+11*32*32] = U(x.r11);
    dst[(Inverse ? outside : inside)+12*32*32] = U(x.r12);
    dst[(Inverse ? outside : inside)+13*32*32] = U(x.r13);
    dst[(Inverse ? outside : inside)+14*32*32] = U(x.r14);
    dst[(Inverse ? outside : inside)+15*32*32] = U(x.r15);
}

PAIR_INLINE int tile_offset(int i, int mask) {
    constexpr int stride = 8*fields*16384;
    const int lower = (mask&4) ? -4*stride : 4*stride;
    const int upper = (mask&8) ? -8*stride : 8*stride;
    return mask*stride+(i&3)*stride+((i&4) ? lower : 0)+((i&8) ? upper : 0);
}

__global__ void __launch_bounds__(256,3) middle(U* data, const Bank* roots) {
    __shared__ TileWord scratch[1088];
    const int lane = threadIdx.x;
    const int field = blockIdx.y;
    const int physical = physical_row(blockIdx.x);
    const int row = row_start(physical);
    const int permuted = outer_lane(lane);
    const int pos = ((permuted/32)*fields+field)*16384+physical*32+permuted%32;
    const Bank* table = roots+field;
    const S q = table->first[0].value;
    const int sub = row*16+lane/16;
    const int start = row*256+lane;
    S x[16];
    #pragma unroll
    for (int i=0; i<16; ++i) x[i] = S(data[pos+tile_offset(i,forward_mask(row))]);
    run<false,4,512>(x,q,table,row);
    reorder<256,16>(x,scratch,lane,0,forward_mask(sub));
    run<false,4,8192>(x,q,table,sub);
    reorder<16,1>(x,scratch,lane,0,(start&2)*4);
    run<false,1,131072>(x,q,table,start);
    terminal(x,q,table,start);
    reorder<1,16>(x,scratch,lane,0,0);
    run<true,4,8192>(x,q,table,sub);
    reorder<16,256>(x,scratch,lane,inverse_mask(sub),0);
    run<true,4,512>(x,q,table,row);
    #pragma unroll
    for (int i=0; i<16; ++i) data[pos+tile_offset(i,inverse_mask(row))] = U(x[i]);
}
#endif
} // namespace detail

inline std::vector<Bank> roots() {
    std::vector<Bank> table(fields);
    for (int j=0; j<fields; ++j) detail::make_roots(table.data()+j,primes[j]);
    return table;
}

#if !defined(COLUMN_KERNELS)
inline void square(const U* input, U* work, const Bank* table) {
    detail::columns<false><<<dim3(256,fields),512>>>(work,input,table);
    detail::middle<<<dim3(512,fields),256>>>(work,table);
    detail::columns<true><<<dim3(256,fields),512>>>(work,work,table);
}
#endif
} // namespace folded_transform
#undef PAIR_INLINE
