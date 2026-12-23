#include <metal_stdlib>
using namespace metal;

constant long B = 1l << 40;
constant long H = B/2;
constant uint taps = 9;
constant uint tail = 13;
constant uint tile = 256;
constant uint tableWords = 34;

struct Args { uint m, count, factor, bits, groups; };
struct Word { uint lo, mid, hi; };
struct Pieces { long low, mid, high; };

// All three primes are 1 modulo 2^24. With R=2^32, m*(2-m)=1 mod R.
inline uint subtractMod(uint x, uint y, uint m) {
    return x-y+(x < y ? m : 0u);
}

inline uint reduce(uint lo, uint hi, uint m) {
    return subtractMod(hi, mulhi(lo*(2u-m), m), m);
}

inline uint multiplyMod(uint x, uint y, uint m) {
    return reduce(x*y, mulhi(x, y), m);
}

inline Word lift(uint x, uint y, uint z) {
    // Input scale 2^24*R^-3. Fuse R^4/(2^24*prefix) into the
    // first Montgomery product of each field, for prefix 1, p, pq.
    const uint p = 3942645761u, q = 4076863489u, r = 4194304001u;
    uint a = multiplyMod(x, 1167663827u, p);
    uint b = subtractMod(multiplyMod(y, 3209755402u, q),
                         multiplyMod(a, 4076863457u, q), q);
    uint pairLo = p*b+a;
    uint pairHi = mulhi(p, b)+uint(pairLo < a);
    uint pairScaled = reduce(pairLo, pairHi, r);
    uint c = subtractMod(multiplyMod(z, 3522412611u, r),
                         multiplyMod(pairScaled, 3155715063u, r), r);

    // Center a+p*b+p*q*c. Include the tie case for full-range controls.
    const uint pqLo = 0xde000001u, pqHi = 0xdf110001u;
    bool negative = c > r/2u;
    if (c == r/2u)
        negative = ((ulong(pairHi) << 32) | pairLo) > (0xdf110001de000001ul >> 1);
    uint lo = pqLo*c+pairLo;
    uint carry = mulhi(pqLo, c)+uint(lo < pairLo);
    uint extra = pairHi+carry;
    uint mid = pqHi*c+extra;
    uint hi = mulhi(pqHi, c)+uint(extra < pairHi)+uint(mid < extra);
    uint mask = 0u-uint(negative);
    uint subLo = 0xd8000001u & mask;
    uint subMid = (0xb1dd0002u & mask)+uint(lo < subLo);
    uint subHi = (0xd9d69a02u & mask)+uint(mid < subMid);
    return {lo-subLo, mid-subMid, hi-subHi};
}

inline uint liveCoefficients(uint m) {
#if defined(UNIT_STAGED)
    return 4*m-1;
#else
    return 4*m+1;
#endif
}

kernel void verifyLift(device const uint *p [[buffer(0)]],
                       device const uint *q [[buffer(1)]],
                       device const uint *r [[buffer(2)]],
                       device Word *raw [[buffer(4)]],
                       constant Args& a [[buffer(6)]],
                       uint i [[thread_position_in_grid]]) {
    if (i < liveCoefficients(a.m)) raw[i] = lift(p[i], q[i], r[i]);
}

kernel void scalarPadding(device const uint *p [[buffer(0)]],
                          device const uint *q [[buffer(1)]],
                          device const uint *r [[buffer(2)]],
                          device atomic_uint *failed [[buffer(5)]],
                          constant Args& a [[buffer(6)]],
                          uint gid [[thread_position_in_grid]]) {
    uint live = liveCoefficients(a.m);
    if (gid >= (1u << 24)-live) return;
    uint i = live+gid;
    if (p[i] | q[i] | r[i]) atomic_store_explicit(failed, 1u, memory_order_relaxed);
}

// Four independent m-word blocks. With D=1 the last slot is checked
// zero padding. With D=16 the boundary pass also lifts the top square.
inline Word readBlock(device const uint *p, device const uint *q, device const uint *r,
                      uint m, uint block, int j) {
    if (uint(j) >= m) return {0, 0, 0};
    uint i = block*m+uint(j);
    return lift(p[i], q[i], r[i]);
}

// Shorten a block shifted by s bits from three consecutive unshifted
// coefficients. The high window is signed, the other two are residues.
inline long shorten(threadgroup const Word *row, uint j, uint s) {
    Word x = row[j+2], y = row[j+1];
    ulong lo = ((ulong(x.mid) << 32) | x.lo) << s;
    ulong mid = (((ulong(y.mid) << 32) | y.lo) >> (40u-s)) | (ulong(y.hi) << (24u+s));
    int hi = as_type<int>(row[j].hi) >> (16u-s);
    return long(lo & ulong(B-1))+long(mid & ulong(B-1))+hi;
}

template<uint Size>
struct Window {
    Word first[Size+10], last[Size+10];
    Word second[Size+2], third[Size+2];
    long2 outer[Size+8];
};

template<uint Size>
inline void readWindow(threadgroup Window<Size>& w, device const uint *p,
                       device const uint *q, device const uint *r, uint m,
                       int first, uint lane, uint stride) {
    for (uint j = lane; j < Size+2; j += stride) {
        int i = first+int(j)-2;
        w.second[j] = readBlock(p, q, r, m, 1, i);
        w.third[j] = readBlock(p, q, r, m, 2, i);
    }
    for (uint j = lane; j < Size+10; j += stride) {
        int i = first+int(j)-10;
        w.first[j] = readBlock(p, q, r, m, 0, i);
        w.last[j] = readBlock(p, q, r, m, 3, i);
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    for (uint j = lane; j < Size+8; j += stride)
#if defined(UNIT_STAGED)
        w.outer[j] = long2(shorten(w.first, j, 0), shorten(w.last, j, 0));
#else
        w.outer[j] = long2(shorten(w.first, j, 16), shorten(w.last, j, 8));
#endif
    threadgroup_barrier(mem_flags::mem_threadgroup);
}

// Split each 40-bit product at bit 20, forming two dot products at once.
struct Product { long2 low, cross, high; };

inline void accumulate(thread Product& sum, long2 x, long u) {
    int2 lo = int2(x & 1048575l);
    int2 hi = int2(x >> 20);
    int a = int(u & 1048575l), b = int(u >> 20);
    sum.low += long2(lo)*long(a);
    sum.cross += long2(lo+hi)*long(a+b);
    sum.high += long2(hi)*long(b);
}

inline long4 productValue(Product sum) {
    long2 mid = sum.cross-sum.low-sum.high;
    long2 low = sum.low+((mid & 1048575l) << 20);
    long2 high = sum.high+(mid >> 20)+(low >> 40);
    return long4(low & (B-1), high);
}

template<uint Size>
inline long4 foldPair(threadgroup const Window<Size>& w, uint j,
                      constant long *u, uint factor) {
    Product sum = {long2(0), long2(0), long2(0)};
    for (uint k = 0; k < taps; ++k) accumulate(sum, w.outer[j+8-k], u[k]);
#if defined(UNIT_STAGED)
    long lower = shorten(w.second, j, 0)-w.outer[j+8].y;
    long upper = shorten(w.third, j, 0)-w.outer[j+8].x;
#else
    long lower = shorten(w.second, j, 12)-shorten(w.last, j+8, 4);
    long upper = shorten(w.third, j, 12)-16l*w.outer[j+8].x;
#endif
    return long(factor)*(long4(long2(lower, upper), 0l, 0l)-productValue(sum));
}

inline Pieces balanced(long low, long high) {
    long q = (low+H) >> 40;
    high += q;
    long h = (high+H) >> 40;
    return {low-q*B, high-h*B, h};
}

inline long diagonal(threadgroup const Pieces *v, uint i) {
    return v[i].low+v[i-1].mid+v[i-2].high;
}

inline long threshold(uint t, uint s) {
    return (((long(128u*t+63u) << 24)+2l*s+1l) << 5);
}

inline long predecessor(uint packed) {
    return threshold(packed >> 24, packed & 0xffffffu);
}

#if defined(UNIT_STAGED)
// Input to the next shared entry uses groups of four adjacent rows.
// Swizzle the global row since the midpoint is in the middle of a group.
inline uint unitPosition(uint i) {
    uint row = i/4096, column = i%4096;
    return ((row/4)*4096+column)*4+row%4;
}
#else
// One 128-lane group. Supply the last three lower coefficients, ten
// midpoint spill terms and both corrections at the starts of the rows.
kernel void streamSeams(device const uint *p [[buffer(0)]],
                        device const uint *q [[buffer(1)]],
                        device const uint *r [[buffer(2)]],
                        device const uint *table [[buffer(3)]],
                        device long *result [[buffer(4)]],
                        constant Args& a [[buffer(6)]],
                        constant long *u [[buffer(7)]],
                        device long4 *edge [[buffer(8)]],
                        uint lane [[thread_index_in_threadgroup]]) {
    threadgroup Window<13> w;
    threadgroup long2 seam[13];
    threadgroup Pieces last[15];
    threadgroup long outgoing[12], quotient[12];
    threadgroup long topSquare;
    if (!lane) {
        uint i = 4*a.m;
        topSquare = long(lift(p[i], q[i], r[i]).lo);
    }
    readWindow(w, p, q, r, a.m, int(a.m)-3, lane, 128);
    if (lane < tail) {
        long4 y = foldPair(w, lane, u, a.factor);
        seam[lane] = y.xz;
        last[lane] = balanced(y.y, y.w);
    } else if (lane < tail+2) {
        last[lane] = {0, 0, 0};
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    if (lane < 12) {
        long k = diagonal(last, lane+3);
        if (!lane) {
            long t = diagonal(last, 2);
            long v = (t+H) >> 40;
            long alpha = (t+predecessor(table[33])) >> 40;
            k += v;
            long c = ((k+128l) & 255l)-128l;
            result[2*a.m] = c+alpha-v;
            k -= c;
        }
        outgoing[lane] = k;
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    if (lane < 12) {
        long next = lane < 11 ? outgoing[lane+1] : 0;
        quotient[lane] = (outgoing[lane] >> 8)+((next & 255l) << 32);
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    if (lane < 23) {
        long4 delta(0);
        if (lane < tail) delta.yw = seam[lane];
        if (lane >= 3) {
            uint i = lane-3;
            if (i < 12) delta.x -= quotient[i];
            Product sum = {long2(0), long2(0), long2(0)};
            for (uint j = 0; j < taps; ++j)
                if (i-j < 12) accumulate(sum, long2(quotient[i-j], 0l), u[j]);
            delta.yw -= 16l*productValue(sum).xz;
            long scale = long(a.factor)*topSquare;
            if (i < taps) delta.x += scale*u[i];
            if (i < 2*taps) delta.y += 16l*scale*u[taps+i];
        }
        edge[lane] = delta;
    }
}
#endif

// Each half has one packed row per group. Slots 0..31 contain eight
// levels each, slot 32 the group's jitter, slot 33 its predecessor.
inline long currentThreshold(threadgroup const uint *row, uint lane) {
    uint level = (row[lane >> 3] >> (4*(lane & 7u))) & 15u;
    return threshold(level, row[32]);
}

kernel void streamTiles(device const uint *p [[buffer(0)]],
                        device const uint *q [[buffer(1)]],
                        device const uint *r [[buffer(2)]],
                        device const uint *table [[buffer(3)]],
                        device long *result [[buffer(4)]],
                        constant Args& a [[buffer(6)]],
                        constant long *u [[buffer(7)]],
                        device const long4 *edge [[buffer(8)]],
                        uint lane [[thread_index_in_threadgroup]],
                        uint group [[threadgroup_position_in_grid]]) {
    threadgroup Window<259> w;
    threadgroup Pieces lower[259], upper[259];
    threadgroup uint levels[68];
    threadgroup int2 shifts[256];
    if (lane < tableWords) {
        levels[lane] = table[tableWords*group+lane];
        levels[tableWords+lane] = table[tableWords*(group+a.groups)+lane];
    }
    int first = int(group*tile)-3;
    readWindow(w, p, q, r, a.m, first, lane, tile);
    for (uint j = lane; j < tile+3; j += tile) {
        int i = first+int(j);
        long4 y(0);
        if (uint(i) < a.m) y = foldPair(w, j, u, a.factor);
        if (i < 20) y += edge[i+3];
        lower[j] = balanced(y.x, y.z);
        upper[j] = balanced(y.y, y.w);
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    uint site = group*tile+lane;
    long2 t(0);
    if (site < a.m) {
        t = long2(diagonal(lower, lane+3), diagonal(upper, lane+3));
        long2 offsets = long2(currentThreshold(levels, lane),
                              currentThreshold(levels+tableWords, lane));
#if defined(UNIT_STAGED)
        if (site+1 == a.m) offsets.y = H;
#endif
        shifts[lane] = int2((t+offsets) >> 40);
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    if (site >= a.m) return;
    long2 previous;
    if (lane) {
        previous = long2(shifts[lane-1]);
    } else {
        previous.x = group ? (diagonal(lower, 2)+predecessor(levels[33])) >> 40 : 0;
        previous.y = (diagonal(upper, 2)+predecessor(levels[67])) >> 40;
    }
    long2 x = t-B*long2(shifts[lane])+previous;
#if defined(UNIT_STAGED)
    result[unitPosition(site)] = x.x;
    result[unitPosition(a.m+site)] = x.y;
#else
    result[site] = x.x;
    result[a.m+site] = x.y;
#endif
}
