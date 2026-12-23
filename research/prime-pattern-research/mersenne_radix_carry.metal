#include <metal_stdlib>
using namespace metal;

constant uint p31 = (1u << 31)-1;
constant ulong p61 = (1ul << 61)-1;
constant uint pairs = RADIX*L;

// A third field checks the evaluation at z=1 before carrying. Reduce
// each SIMD group's sum so even the largest 11M grid fits a uint total.
constant uint checkPrime = 8191u;

inline uint checkResidue(long x) {
    ulong a = abs(x);
    uint pieces = uint(a & checkPrime) + uint((a >> 13) & checkPrime)
                + uint((a >> 26) & checkPrime) + uint((a >> 39) & checkPrime)
                + uint(a >> 52);
    uint r = pieces % checkPrime;
    return x < 0 && r ? checkPrime-r : r;
}

inline uint checkTerm(uint x, uint shift) {
    return ((x << shift) & checkPrime) | (x >> (13-shift));
}

// Each 16-bit descriptor holds shifts for both fields and a digit width.
inline uint width(uint descriptor) { return 32 + ((descriptor >> 11) & 15u); }
inline uint shift31(uint descriptor) { return descriptor & 31u; }
inline uint shift61(uint descriptor) { return (descriptor >> 5) & 63u; }

inline void checkSum(uint even, uint odd, uint2 meta, uint lane, device atomic_uint *total) {
    uint s = meta.y >> 24;
    uint next = (s + width(meta.x) - CHECK_STEP) % 13;
    uint sum = simd_sum(checkTerm(even, s) + checkTerm(odd, next));
    if (!lane) atomic_fetch_add_explicit(total, sum % checkPrime, memory_order_relaxed);
}

inline uint rot31(uint x, uint shift) {
    return ((x << shift) & p31) | (x >> (31-shift));
}

inline ulong rot61(ulong x, uint shift) {
    return ((x << shift) & p61) | (x >> (61-shift));
}

inline uint weight31(long x, uint descriptor) {
    long small = (x & long(p31)) + (x >> 31);
    if (small < 0) small += p31;
    if (small >= p31) small -= p31;
    return rot31(uint(small), shift31(descriptor));
}

inline ulong weight61(long x, uint descriptor) {
    return rot61(ulong(x < 0 ? x + long(p61) : x), shift61(descriptor));
}

kernel void weight(device const long2 *digits [[buffer(0)]],
                   device const uint2 *metadata [[buffer(1)]],
                   device uint2 *narrow [[buffer(2)]],
                   device ulong2 *wide [[buffer(3)]],
                   device atomic_uint *counts [[buffer(6)]],
                   uint lane [[thread_index_in_simdgroup]],
                   uint i [[thread_position_in_grid]]) {
    uint2 meta = metadata[i];
    uint desc = meta.x;
    long2 d = digits[i];
    narrow[i] = uint2(weight31(d.x, desc), weight31(d.y, desc >> 16));
    wide[i] = ulong2(weight61(d.x, desc), weight61(d.y, desc >> 16));
    checkSum(checkResidue(d.x), checkResidue(d.y), meta, lane, counts+4);
}

inline void count_event(device atomic_uint *counts, unsigned slot) {
    atomic_fetch_add_explicit(counts+slot, 1u, memory_order_relaxed);
}

struct Split { long digit, carry; };

inline Split balance(long value, uint bits) {
    long bias = 1l << (bits-1);
    long biased = value + bias;
    return {(biased & (2*bias-1))-bias, biased >> bits};
}

inline Split reconstruct(uint x, ulong y, uint desc, uint parity, long incoming,
                         device atomic_uint *counts, thread uint& residue) {
    uint a = rot31(x, 31-shift31(desc));
    ulong b = rot61(y, 61-shift61(desc));
    // (2^31-1)^-1 = 2^31+1 modulo 2^61-1.
    ulong diff = b + p61 - a;
    if (diff >= p61) diff -= p61;
    ulong t = diff + rot61(diff, 31);
    if (t >= p61) t -= p61;
    long u = long(t);
    if (t > (p61 >> 1)) u -= long(p61);
    if ((uint(u) ^ a ^ parity) & 1u) {
        u += u < 0 ? long(p61) : -long(p61);
        count_event(counts, 0);
    }
    if (abs(u) >= (15ul << 57)) count_event(counts, 1);
    // 2^31-1 is 31 modulo 8191. This is the uncarried coefficient.
    residue = (31*checkResidue(u) + a%checkPrime) % checkPrime;

    // Split u*(2^31-1)+a without constructing a signed 92-bit word.
    // Retain the low bits of u<<31, then add its signed high part
    // directly to the carry. Widths in this experiment are 35 through 40.
    uint bits = width(desc);
    long low = long((ulong(u) << 31) & ((1ul << bits)-1));
    Split result = balance(low + long(a) - u + incoming, bits);
    result.carry += u >> (bits-31);
    return result;
}

kernel void combine(device const long *digits [[buffer(0)]],
                    device const uint2 *metadata [[buffer(1)]],
                    device const uint2 *narrow [[buffer(2)]],
                    device const ulong2 *wide [[buffer(3)]],
                    device long2 *partial [[buffer(4)]],
                    device long *carries [[buffer(5)]],
                    device atomic_uint *counts [[buffer(6)]],
                    uint lane [[thread_index_in_simdgroup]],
                    uint i [[thread_position_in_grid]]) {
    uint2 meta = metadata[i];
    uint parity = uint(digits[meta.y & 0xffffffu]) & 1;
    uint2 x = narrow[i];
    ulong2 y = wide[i];
    uint even, odd;
    Split a = reconstruct(x.x, y.x, meta.x, parity, 0, counts, even);
    Split b = reconstruct(x.y, y.y, meta.x >> 16, 0, a.carry, counts, odd);
    checkSum(even, odd, meta, lane, counts+5);
    partial[i] = long2(a.digit, b.digit);
    carries[i] = b.carry;
}

// Natural pair t has row t mod RADIX and binary index t mod L.
// The binary dimension is transposed in memory for the width transform.
inline uint previous(uint i) {
    uint row = i/L;
    uint offset = i%L;
    uint prior = offset >= W ? offset-W : L-W+((offset-1) & (W-1));
    return (row == 0 ? RADIX-1 : row-1)*L + prior;
}

kernel void propagate(device const uint2 *metadata [[buffer(1)]],
                      device long2 *partial [[buffer(4)]],
                      device long *carries [[buffer(5)]],
                      device atomic_uint *counts [[buffer(6)]],
                      uint i [[thread_position_in_grid]]) {
    uint desc = metadata[i].x;
    long2 d = partial[i];
    Split a = balance(d.x + carries[previous(i)], width(desc));
    Split b = balance(d.y + a.carry, width(desc >> 16));
    partial[i] = long2(a.digit, b.digit);
    carries[pairs+i] = b.carry;
    if (b.carry) count_event(counts, 2);
}

kernel void close_cycle(device long2 *result [[buffer(0)]],
                        device const uint2 *metadata [[buffer(1)]],
                        device const long2 *partial [[buffer(4)]],
                        device const long *carries [[buffer(5)]],
                        device atomic_uint *counts [[buffer(6)]],
                        uint i [[thread_position_in_grid]]) {
    uint desc = metadata[i].x;
    long2 d = partial[i];
    Split a = balance(d.x + carries[pairs+previous(i)], width(desc));
    Split b = balance(d.y + a.carry, width(desc >> 16));
    result[i] = long2(a.digit, b.digit);
    // An unusually long carry chain invalidates the whole trial.
    if (b.carry) count_event(counts, 3);
}
