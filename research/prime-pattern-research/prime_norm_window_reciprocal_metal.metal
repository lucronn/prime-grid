#include <metal_stdlib>
using namespace metal;

constant long B = 1l << 36;
constant long H = B/2;
constant uint lanes = 256;
constant uint tile = lanes-3;
constant uint radius = 57;
constant uint spill = 59;
constant uint tail = 3+spill;
constant uint corrections = 118;

struct Args { uint m, count, factor, bits, groups; };
struct Word { uint lo, mid, hi; };
struct Pieces { long low, mid, high; };

// Split the unshifted coefficient without constructing a 96-bit integer.
inline Pieces unpackRaw(device const Word *w, uint bits) {
    Word x = w[0];
    ulong bottom = (ulong(x.mid) << 32) | x.lo;
    ulong top = (ulong(x.hi) << 32) | x.mid;
    long low = long((bottom >> bits) & ulong(B-1));
    low += long(w[1].lo & ((1u << bits)-1)) << (36-bits);
    long mid = long((top >> (4+bits)) & ulong(B-1)) + (low >> 36);
    long high = (as_type<int>(x.hi) >> (8+bits)) + (mid >> 36);
    return {low & (B-1), mid & (B-1), high};
}

inline long shorten(device const Word *w, int i, constant Args& a) {
    long result = 0;
    if (uint(i) < a.m) result = unpackRaw(w+i, a.bits).low;
    if (uint(i-1) < a.m) result += unpackRaw(w+i-1, a.bits).mid;
    if (uint(i-2) < a.m) result += unpackRaw(w+i-2, a.bits).high;
    return result;
}

// Three exact signed dot products of the halves of a 36-bit tap.
// The two source rows share the tap. Retain a low word and a
// signed coefficient of B for each result until the very last sum.
struct Product { long2 low, cross, high; };

inline void accumulate(thread Product& p, long2 x, long u) {
    int2 lo = int2(x & 262143l);
    int2 hi = int2(x >> 18);
    int a = int(u & 262143l), b = int(u >> 18);
    p.low += long2(lo)*long(a);
    p.high += long2(hi)*long(b);
    p.cross += long2(lo+hi)*long(a+b);
}

inline long4 productValue(Product p) {
    long2 mid = p.cross-p.low-p.high;
    long2 low = p.low+((mid & 262143l) << 18);
    long2 high = p.high+(mid >> 18)+(low >> 36);
    return long4(low & (B-1), high);
}

inline void loadOuter(device const Word *raw, constant Args& a,
                      threadgroup long2 *outer, int start, uint j) {
    if (uint(start) >= a.m+2) {
        outer[j] = long2(0);
        return;
    }
    outer[j] = long2(shorten(raw, start, a), shorten(raw+3*a.m, start, a));
}

inline long4 foldPair(long2 inner, constant Args& a, constant long *u,
                      threadgroup const long2 *outer, uint lane) {
    Product sum = {long2(0), long2(0), long2(0)};
    for (uint j = 0; j < a.count; ++j)
        accumulate(sum, outer[radius+lane-j], u[j]);
    long2 diff = inner-outer[radius+lane].yx;
    return long(a.factor)*(long4(diff, 0l, 0l)-productValue(sum));
}

inline long4 folded(device const Word *raw, constant Args& a, constant long *u,
                    threadgroup const long2 *outer, uint lane, int i) {
    long2 inner(shorten(raw+a.m, i, a), shorten(raw+2*a.m, i, a));
    return foldPair(inner, a, u, outer, lane);
}

inline Pieces balanced(long low, long high) {
    long q = (low+H) >> 36;
    high += q;
    long h = (high+H) >> 36;
    return {low-q*B, high-h*B, h};
}

inline long diag(threadgroup const Pieces *v, uint i) {
    return v[i].low + v[i-1].mid + v[i-2].high;
}

inline long emit(threadgroup const Pieces *v, uint i) {
    long previous = (diag(v, i-1)+H) >> 36;
    return ((diag(v, i)+H) & (B-1))-H+previous;
}

// Compute the two seams once. slots 0..2 precede the ordinary row.
// In each long4 the first pair are low terms, the second pair high.
inline void writeEdges(long4 y, constant Args& a, constant long *u, device long4 *edge,
                       threadgroup long2 *seam, threadgroup Pieces *last,
                       threadgroup long *outgoing, uint lane) {
    if (lane < tail) {
        seam[lane] = y.xz;
        last[lane] = balanced(y.y, y.w);
    } else if (lane < tail+2) {
        last[lane] = {0, 0, 0};
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    if (lane < spill+2) {
        long k = diag(last, lane+3);
        if (!lane) k += (diag(last, 2)+H) >> 36;
        outgoing[lane] = k;
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    if (lane < 3+corrections) {
        long4 delta(0);
        if (lane < tail) delta.yw = seam[lane];
        if (lane >= 3) {
            uint i = lane-3;
            if (i < spill+2) delta.x -= outgoing[i];
            Product sum = {long2(0), long2(0), long2(0)};
            for (uint j = 0; j < a.count; ++j) {
                if (i-j < spill+2) accumulate(sum, long2(outgoing[i-j], 0l), u[j]);
            }
            delta.yw -= productValue(sum).xz;
        }
        edge[lane] = delta;
    }
}

kernel void boundaries(device const Word *raw [[buffer(0)]],
                       constant Args& a [[buffer(1)]], constant long *u [[buffer(2)]],
                       device long4 *edge [[buffer(3)]],
                       uint lane [[thread_index_in_threadgroup]]) {
    threadgroup long2 outer[radius+tail];
    threadgroup long2 seam[tail];
    threadgroup Pieces last[tail+2];
    threadgroup long outgoing[spill+2];
    if (lane < radius+tail)
        loadOuter(raw, a, outer, int(a.m)-3-int(radius)+int(lane), lane);
    threadgroup_barrier(mem_flags::mem_threadgroup);
    long4 y(0);
    if (lane < tail) y = folded(raw, a, u, outer, lane, int(a.m)-3+int(lane));
    writeEdges(y, a, u, edge, seam, last, outgoing, lane);
}

inline Word packPieces(Pieces d) {
    ulong lo = ulong(d.low+H), mid = ulong(d.mid+H);
    return {uint(lo), uint((lo >> 32) | (mid << 4)), uint((mid >> 28) | (ulong(d.high) << 8))};
}

inline Pieces readPieces(Word x) {
    return {long(x.lo | (ulong(x.mid & 15u) << 32))-H,
            long((x.mid >> 4) | (ulong(x.hi & 255u) << 28))-H,
            as_type<int>(x.hi) >> 8};
}

inline long4 site(device const Word *raw, constant Args& a, constant long *u,
                  device const long4 *edge, threadgroup const long2 *outer,
                  uint lane, int i) {
    long4 y(0);
    if (uint(i) < a.m) y = folded(raw, a, u, outer, lane, i);
    if (i < int(corrections)) y += edge[i+3];
    return y;
}

kernel void materialize(device const Word *raw [[buffer(0)]],
                        constant Args& a [[buffer(1)]], constant long *u [[buffer(2)]],
                        device const long4 *edge [[buffer(3)]], device Word *work [[buffer(4)]],
                        uint lane [[thread_index_in_threadgroup]],
                        uint group [[threadgroup_position_in_grid]]) {
    threadgroup long2 outer[lanes+radius];
    int first = int(group*lanes);
    for (uint j = lane; j < lanes+radius; j += lanes)
        loadOuter(raw, a, outer, first-int(radius)+int(j), j);
    threadgroup_barrier(mem_flags::mem_threadgroup);
    uint i = uint(first)+lane;
    if (i >= a.m) return;
    long4 y = site(raw, a, u, edge, outer, lane, int(i));
    work[i] = packPieces(balanced(y.x, y.z));
    work[i+a.m] = packPieces(balanced(y.y, y.w));
}

inline uint binIndex(long d) {
    return min(255u, uint(abs(long(abs(d))-B/4) >> 26));
}

inline void outputTile(threadgroup const Pieces *lower, threadgroup const Pieces *upper,
                       threadgroup atomic_uint *counts, device long *digits,
                       device uint *histograms, uint m, uint group, uint lane, int i) {
#ifndef FIXED_ZERO_SHIFT
    atomic_store_explicit(counts+lane, 0, memory_order_relaxed);
#endif
    threadgroup_barrier(mem_flags::mem_threadgroup);
    if (lane >= 3 && uint(i) < m) {
        long x = emit(lower, lane), y = emit(upper, lane);
        digits[i] = x;
        digits[m+i] = y;
#ifndef FIXED_ZERO_SHIFT
        atomic_fetch_add_explicit(counts+binIndex(x), 1u, memory_order_relaxed);
        atomic_fetch_add_explicit(counts+binIndex(y), 1u, memory_order_relaxed);
#endif
    }
#ifndef FIXED_ZERO_SHIFT
    threadgroup_barrier(mem_flags::mem_threadgroup);
    histograms[group*lanes+lane] = atomic_load_explicit(counts+lane, memory_order_relaxed);
#endif
}

kernel void finishTiles(constant Args& a [[buffer(1)]], device const Word *work [[buffer(4)]],
                        device long *digits [[buffer(5)]], device uint *histograms [[buffer(6)]],
                        uint lane [[thread_index_in_threadgroup]],
                        uint group [[threadgroup_position_in_grid]]) {
    threadgroup Pieces lower[lanes], upper[lanes];
    threadgroup atomic_uint counts[lanes];
    int i = int(group*tile+lane)-3;
    if (uint(i) < a.m) lower[lane] = readPieces(work[i]);
    else lower[lane] = {0,0,0};
    if (i < int(a.m)) upper[lane] = readPieces(work[int(a.m)+i]);
    else upper[lane] = {0,0,0};
    outputTile(lower, upper, counts, digits, histograms, a.m, group, lane, i);
}

kernel void fusedTiles(device const Word *raw [[buffer(0)]],
                       constant Args& a [[buffer(1)]], constant long *u [[buffer(2)]],
                       device const long4 *edge [[buffer(3)]],
                       device long *digits [[buffer(5)]], device uint *histograms [[buffer(6)]],
                       uint lane [[thread_index_in_threadgroup]],
                       uint group [[threadgroup_position_in_grid]]) {
    threadgroup long2 outer[lanes+radius];
    threadgroup Pieces lower[lanes], upper[lanes];
    threadgroup atomic_uint counts[lanes];
    int first = int(group*tile)-3;
    for (uint j = lane; j < lanes+radius; j += lanes)
        loadOuter(raw, a, outer, first-int(radius)+int(j), j);
    threadgroup_barrier(mem_flags::mem_threadgroup);
    int i = first+int(lane);
    long4 y = site(raw, a, u, edge, outer, lane, i);
    lower[lane] = balanced(y.x, y.z);
    upper[lane] = balanced(y.y, y.w);
    outputTile(lower, upper, counts, digits, histograms, a.m, group, lane, i);
}

kernel void partialCounts(constant Args& a [[buffer(1)]], device const uint *histograms [[buffer(6)]],
                          device uint *partial [[buffer(7)]], uint lane [[thread_index_in_threadgroup]],
                          uint group [[threadgroup_position_in_grid]]) {
    uint total = 0;
    for (uint j = group*64; j < min(group*64+64, a.groups); ++j)
        total += histograms[j*lanes+lane];
    partial[group*lanes+lane] = total;
}

kernel void chooseShift(constant Args& a [[buffer(1)]], device const uint *partial [[buffer(7)]],
                        device ulong *answer [[buffer(8)]], uint lane [[thread_index_in_threadgroup]]) {
    threadgroup uint hist[lanes];
    threadgroup ulong scores[6];
    uint sum = uint(lane == 255);
    for (uint j = 0; j < (a.groups+63)/64; ++j) sum += partial[j*lanes+lane];
    hist[lane] = sum;
    threadgroup_barrier(mem_flags::mem_threadgroup);
    if (lane < 6) {
        ulong total = 0;
        for (uint j = 0; j < lanes; ++j) {
            uint left = ((256+j) << lane) & 1023u;
            uint right = ((257+j) << lane) & 1023u;
            uint high = max(min(left, 1024-left), min(right, 1024-right));
            total += ulong(hist[j])*(high*high);
        }
        scores[lane] = total;
        answer[lane] = total;
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    if (!lane) {
        uint best = 0;
        for (uint s = 1; s < 6; ++s) if (scores[s] < scores[best]) best = s;
        answer[6] = best;
    }
}
