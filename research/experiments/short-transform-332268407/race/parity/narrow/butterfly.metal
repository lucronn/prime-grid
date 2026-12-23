#include <metal_stdlib>
using namespace metal;

// Reference arithmetic follows PRPLL's non-PTX cmul4 with CMUL61=11.
// Each table entry is 4 times the corresponding ordinary field element.
constant ulong M61 = (1ul << 61) - 1;
struct Wide { ulong hi, lo; };

inline Wide product64(ulong a, ulong b) {
    uint al = a, ah = a >> 32, bl = b, bh = b >> 32;
    ulong ll = ulong(al)*bl;
    ulong lh = ulong(al)*bh + (ll >> 32);
    ulong hl = ulong(ah)*bl + uint(lh);
    ulong hh = ulong(ah)*bh + (lh >> 32) + (hl >> 32);
    return {hh, (hl << 32) | uint(ll)};
}

inline ulong combine(ulong a, ulong b, Wide z) {
    Wide p = product64(a, b);
    ulong lo = p.lo + z.lo;
    ulong hi = p.hi + z.hi + (lo < p.lo);
    ulong v = (hi << 1) + (lo >> 2);
    return (v & M61) + (v >> 61);
}

inline ulong2 cmul4(ulong2 a, ulong2 b) {
    Wide k = product64(b.x, a.x + a.y);
    return ulong2(combine(a.y, 8*M61 - (b.y+b.x), k),
                  combine(a.x, b.y + (4*M61 - b.x), k));
}

inline void butterfly(thread ulong2& a, thread ulong2& b, ulong2 w) {
    ulong2 sum = a+b;
    ulong2 diff = a+(2*M61-b);
    a = (sum & M61) + (sum >> 61);
    b = cmul4((diff & M61) + (diff >> 61), w);
}

// A signed 32-bit word can represent any field element. Correct only
// overflow of the signed representation, leaving redundant values valid.
template<uint S, bool Sub>
inline int2 addField(int2 x, int2 y) {
    uint2 a = as_type<uint2>(x), b = as_type<uint2>(y);
    uint2 v = Sub ? a-b : a+b;
    uint2 mask = (a^v) & (Sub ? (a^b) : (b^v));
    uint d = (1u << S)+1;
    uint2 correction = select(uint2(0u-d), uint2(d), as_type<int2>(v) < 0);
    return as_type<int2>(v + select(uint2(0u), correction, as_type<int2>(mask) < 0));
}

template<uint S>
inline int2 cmul32(int2 x, int2 w) {
    // q=2^32-2^S-1, R=2^32. The stored twiddle is w*R mod q
    // centered in [-q/2,q/2]. Both dot products fit in a signed long.
    long re = long(x.x)*w.x - long(x.y)*w.y;
    long im = long(x.x)*w.y + long(x.y)*w.x;
    uint2 lo = uint2(uint(re), uint(im));
    int2 hi = int2(int(re >> 32), int(im >> 32));
    // a = -lo/q mod R. The quotient (T + a*q)/R = hi + ceil(a*q/R).
    // Keep the signed high product to account for the carry into hi.
    int2 a = as_type<int2>(lo - (lo << S));
    return addField<S,false>(hi, a - mulhi(a, int2((1 << S)+1)));
}

template<uint S>
inline void step32(thread int2& a, thread int2& b, int2 w) {
    int2 d = addField<S,true>(a, b);
    a = addField<S,false>(a, b);
    b = cmul32<S>(d, w);
}

inline void butterfly(thread int4& a, thread int4& b, int4 w) {
    int2 x = a.xy, y = b.xy, u = a.zw, v = b.zw;
    step32<23>(x, y, w.xy);
    step32<24>(u, v, w.zw);
    a = int4(x,u);
    b = int4(y,v);
}

// q < R/2 gives room for one extra term in a dot product, since 2q^2 < Rq.
template<uint Q>
inline uint2 mont31(ulong re, ulong im) {
    uint2 lo = uint2(uint(re), uint(im));
    uint2 hi = uint2(uint(re >> 32), uint(im >> 32));
    constexpr uint inverse = 0u - Q - 2u;
    uint2 diff = hi - mulhi(lo*inverse,uint2(Q));
    return min(diff,diff+Q);
}

template<uint Q>
inline void step31(thread uint2& x, thread uint2& y, uint2 w) {
    uint2 sum = x+y, d = x-y;
    x = min(sum, sum-Q);
    d = min(d, d+Q);
    y = mont31<Q>(ulong(d.x)*w.x + ulong(d.y)*(Q-w.y),
                  ulong(d.x)*w.y + ulong(d.y)*w.x);
}

inline void butterfly(thread uint4& a, thread uint4& b, uint4 w) {
    uint2 x = a.xy, y = b.xy, u = a.zw, v = b.zw;
    step31<2046820351u>(x, y, w.xy);
    step31<2063597567u>(u, v, w.zw);
    a = uint4(x,u);
    b = uint4(y,v);
}

// The pointwise square consumes exactly the representation returned by
// the forward transform. Both paired fields use Montgomery coordinates.
inline ulong fold61(Wide t) {
    ulong z = (t.lo & M61) + (t.lo >> 61) + (t.hi << 3);
    return (z & M61) + (z >> 61);
}

inline ulong2 squared(ulong2 a) {
    return ulong2(fold61(product64(a.x+a.y, a.x+2*M61-a.y)),
                  fold61(product64(2*a.x,a.y)));
}

template<uint S>
inline int2 centered(int2 v) {
    constexpr uint q = 0u - (1u << S) - 1u;
    constexpr int limit = int(q >> 1);
    uint2 bits = as_type<uint2>(v);
    return as_type<int2>(select(select(bits, bits-q, v>limit), bits+q, v < -limit));
}

inline int4 squared(int4 a) {
    return int4(cmul32<23>(a.xy, centered<23>(a.xy)),
                cmul32<24>(a.zw, centered<24>(a.zw)));
}

template<uint Q>
inline uint2 square31(uint2 a) {
    return mont31<Q>(ulong(a.x+a.y)*(a.x+Q-a.y), ulong(2*a.x)*a.y);
}

inline uint4 squared(uint4 a) {
    return uint4(square31<2046820351u>(a.xy), square31<2063597567u>(a.zw));
}

template<typename T>
inline void dif(thread T& a, thread T& b, constant const T* table, uint lane) {
    #pragma unroll
    for (uint stage = 0; stage < 6; ++stage) {
        butterfly(a, b, table[(lane << stage) & 31]);
        if (stage < 5) {
            uint bit = 16 >> stage;
            bool upper = (lane & bit) != 0;
            uint4 send = as_type<uint4>(upper ? a : b);
            T other = as_type<T>(simd_shuffle_xor(send, ushort(bit)));
            if (upper) a = other;
            else b = other;
        }
    }
}

// One 64-point radix-2 DIF per SIMD group. With four passes, reuse
// the values in registers. The unnormalized DFT satisfies F^4 = 64^2 I.
// Two passes compute 64 times a cyclic square, in reverse frequency order.
template<typename T>
inline void transform(device const T* input, device T* output,
                      constant const T* table, uint index, uint passes) {
    uint lane = index & 31;
    uint base = (index-lane)*2;
    T a = input[base+lane], b = input[base+lane+32];
    ushort src = ushort(reverse_bits(lane) >> 27);
    #pragma unroll
    for (uint i=0; i<passes; ++i) {
        if (i) {
            a = as_type<T>(simd_shuffle(as_type<uint4>(a), src));
            b = as_type<T>(simd_shuffle(as_type<uint4>(b), src));
        }
        dif(a,b,table,lane);
        if (passes == 2 && i == 0) {
            a = squared(a);
            b = squared(b);
        }
    }
    output[base+2*lane] = a;
    output[base+2*lane+1] = b;
}

constant uint transformCount [[function_constant(0)]];

kernel void mersenne61(device const ulong2* input, device ulong2* output,
                       constant const ulong2* table, uint i [[thread_position_in_grid]]) {
    transform(input, output, table, i, transformCount);
}
kernel void pair32(device const int4* input, device int4* output,
                   constant const int4* table, uint i [[thread_position_in_grid]]) {
    transform(input, output, table, i, transformCount);
}
kernel void pair31(device const uint4* input, device uint4* output,
                   constant const uint4* table, uint i [[thread_position_in_grid]]) {
    transform(input, output, table, i, transformCount);
}
