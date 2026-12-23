#include <metal_stdlib>
using namespace metal;

// Logical digit j begins at ceil(j*332268407/2^23). The even digit of
// pair d has excess (-2*d*5112695) mod 2^23 over its ideal bit position.
constant uint crtMask = 8388607u;
constant uint crtHalf = 4194304u;
constant uint crtRem = 5112695u;

// C = m*(2^31-1) + r, with both m and r centered. This represents every
// integer in the centered CRT interval exactly once, including both ends.
struct CrtCoefficient {
    long m;
    int r;
};

inline CrtCoefficient crtDecode(uint a, uint b, uint c) {
    const uint p0 = 2046820351u;
    const uint p1 = 2063597567u;
    const uint p2 = 2147483647u;
    bool neg = c > (p2 >> 1);
    int r = int(c) - (neg ? int(p2) : 0);

    // m mod p_i = (residue_i - r) / p2. Inputs u,v are below 2*p_i.
    // Shoup multiplication by p2^-1, with floor(2^32 * inverse / p_i).
    uint u = a + ((neg ? p2 : p0) - c);
    uint v = b + ((neg ? p2 : p1) - c);
    uint x = u * 1364546921u - mulhi(u, 2863311573u) * p0;
    uint y = v * 412719538u - mulhi(v, 858993510u) * p1;
    x = min(x, x - p0);
    y = min(y, y - p1);

    // p1 - p0 = 2^24, whose inverse modulo p1 is 123.
    uint delta = x + p1 - y;
    uint t = (delta & 0xffffffu) * 123u + (delta >> 24);
    t = min(t, t - p1);
    long m = long(ulong(p0) * ulong(t) + x);
    if (m > 2111906748204843008L) m -= 4223813496409686017L;
    return {m, r};
}

inline uint crtNear(CrtCoefficient c) {
    // 15*p0*p1/32 = 1979912576442040320 + 15/32. Only equality
    // in the high limb needs the sign-adjusted low limb.
    long m = c.m < 0 ? -c.m : c.m;
    int r = c.m < 0 ? -c.r : c.r;
    return uint(m > 1979912576442040320L ||
                (m == 1979912576442040320L && r >= 1006632960));
}

// Split top*2^31 + low into a balanced (31+width)-bit digit and a carry.
// Only the low 31 bits of low participate. Width is either 8 or 9.
inline long crtSplit(long top, uint low, uint width, thread long& carry) {
    uint shift = 32u - width;
    int hi = as_type<int>(uint(top) << shift) >> shift;
    carry = (top >> width) + long(hi < 0);
    return as_type<long>(uint2((low & 0x7fffffffu) | (uint(hi) << 31),
                               uint(hi >> 1)));
}

inline long crtDigit(CrtCoefficient c, uint width, thread long& carry) {
    long tail = long(c.r) + carry - c.m;
    return crtSplit(c.m + (tail >> 31), uint(tail), width, carry);
}

// A pair's outgoing carry is computed with zero incoming carry. Absorb
// the true incoming carry in its first digit, then keep the small excess
// in the second. This preserves the value even at a rounding boundary.
inline long2 crtFixPair(long2 digits, long incoming, uint width) {
    long v = digits.x + incoming;
    long correction;
    long first = crtSplit(v >> 31, uint(v), width, correction);
    return long2(first, digits.y + correction);
}

kernel void crtCarry(device const uint* residues [[buffer(0)]],
                     device const long* prior [[buffer(1)]],
                     device long* next [[buffer(2)]],
                     device long* scratch [[buffer(3)]],
                     device atomic_uint* counters [[buffer(4)]],
                     uint d [[thread_position_in_grid]],
                     uint lane [[thread_index_in_simdgroup]],
                     uint lanes [[threads_per_simdgroup]]) {
    device const uint2* pairs = reinterpret_cast<device const uint2*>(residues);
    uint pos = pairLocation(d);
    uint2 a = pairs[pos];
    uint2 b = pairs[crtHalf + pos];
    uint2 c = pairs[2 * crtHalf + pos];
    CrtCoefficient even = crtDecode(a.x, b.x, c.x);
    CrtCoefficient odd = crtDecode(a.y, b.y, c.y);

    // Cross terms occur twice. Of the two diagonal terms at index 2d,
    // only the one with excess below N/2 contributes to the parity.
    uint extra = 0u - d * crtRem;
    uint j = d + (extra & crtHalf);
    uint expected = uint(prior[2*pairLocation(j>>1)+(j&1)]);
    uint misses = ((uint(even.m) ^ uint(even.r) ^ expected) & 1u)
                + ((uint(odd.m) ^ uint(odd.r)) & 1u);
    uint nearCount = crtNear(even) + crtNear(odd);
    if (misses) atomic_fetch_add_explicit(counters, misses, memory_order_relaxed);
    if (nearCount) atomic_fetch_add_explicit(counters + 1, nearCount, memory_order_relaxed);

    uint e0 = (extra << 1) & crtMask;
    uint e1 = (e0 - crtRem) & crtMask;
    uint width = 8u + uint(e0 < crtRem);
    long carry = 0;
    long first = crtDigit(even, width, carry);
    long second = crtDigit(odd, 8u + uint(e1 < crtRem), carry);
    long2 digits(first, second);

    // Only SIMD boundaries need a second dispatch. Leave each group's
    // first pair unadjusted until the preceding group has written scratch.
    uint2 prev = simd_shuffle_up(as_type<uint2>(carry), ushort(1));
    if (lane != 0) digits = crtFixPair(digits, as_type<long>(prev), width);
    if (lane + 1 == lanes) scratch[d / lanes] = carry;
    reinterpret_cast<device long2*>(next)[pos] = digits;
}

kernel void crtFinish(device long* next [[buffer(0)]],
                      device const long* scratch [[buffer(1)]],
                      uint group [[thread_position_in_grid]],
                      uint lanes [[threads_per_simdgroup]]) {
    uint d = group * lanes;
    if (d >= crtHalf) return;
    uint prev = group == 0 ? crtHalf / lanes - 1 : group - 1;
    uint e0 = (0u - 2u * d * crtRem) & crtMask;
    device long2* pairs = reinterpret_cast<device long2*>(next);
    uint pos = pairLocation(d);
    pairs[pos] = crtFixPair(pairs[pos], scratch[prev], 8u + uint(e0 < crtRem));
}
