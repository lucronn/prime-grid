#include <metal_stdlib>
using namespace metal;

constant uint phiCrtLength = 4718592u;
constant uint phiCrtP0 = 4076863487u;
constant uint phiCrtP1 = 4020240383u;
constant uint phiCrtP2 = 3963617279u;

inline int phiCrtCenter(uint x, uint p) {
    return as_type<int>(x > (p >> 1) ? x - p : x);
}

// For d = 27*2^21 the primes are 72d-1, 71d-1 and 70d-1. To reduce
// k*v modulo k*step-1, subtract the modulus times round(v/step).
// Here |v| < 2^32, step = d or 2d. Reducing v to its high bits makes
// the round exact with a short reciprocal: floor(n/54) = n*4855 >> 18
// for 0 <= n <= 8500 since 54*4855 - 2^18 = 26 and 8500*26 < 2^18.
// The 4320 bias makes n positive and is divisible by both 54 and 108.
inline int phiCrtReduce(long v, uint k, uint p, bool twice) {
    int high = int(v >> 20);
    uint quotient = twice
        ? ((uint(high + 4320 + 54) * 4855u) >> 19) - 40u
        : ((uint(high + 4320 + 27) * 4855u) >> 18) - 80u;
    // The remainder is at most (p+1)/2 + 76 in magnitude. The low
    // 32 bits of the subtraction therefore give the signed result.
    uint bits = uint(v) * k - quotient * p;
    int r = as_type<int>(bits);
    int limit = int(p >> 1);
    if (r > limit) bits -= p;
    if (r < -limit) bits += p;
    return as_type<int>(bits);
}

// Return the balanced digit and its carry. Center each mixed-radix
// digit to represent exactly the interval [-(P-1)/2, (P-1)/2].
inline long2 phiCrtDecode(uint a, uint b, uint c, thread bool& outside) {
    int x = phiCrtCenter(a, phiCrtP0);
    int y = phiCrtCenter(b, phiCrtP1);
    int z = phiCrtCenter(c, phiCrtP2);
    // p0^-1 mod p1 = 71, p0^-1 mod p2 = 35, p1^-1 mod p2 = 70.
    int t = phiCrtReduce(long(y) - x, 71u, phiCrtP1, false);
    int u = phiCrtReduce(long(z) - x, 35u, phiCrtP2, true);
    int v = phiCrtReduce(long(u) - t, 70u, phiCrtP2, false);

    // C = x + p0*t + p0*p1*v. With R=2^32, p0=R-218103809 and
    // p0*p1=3816087550*R+492830721. Both sums fit in signed longs.
    long tail = long(x) - 218103809L * t + 492830721L * v;
    long top = 3816087550L * v + t + (tail >> 32);
    uint low = uint(tail);

    // 3*L*(2^35+2^24)^2 is exactly this many multiples of 2^32.
    const long bound = 3894910917946638336L;
    outside = outside || top < -bound || top > bound || (top == bound && low != 0);
    int digitHi = as_type<int>(uint(top) << 28) >> 28;
    long digit = as_type<long>(uint2(low, uint(digitHi)));
    return long2(digit, (top + 8) >> 4);
}

kernel void crtSplit(device const uint2* residues [[buffer(0)]],
                     device long2* low [[buffer(1)]],
                     device long2* carry [[buffer(2)]],
                     device atomic_uint* flag [[buffer(3)]],
                     uint i [[thread_position_in_grid]]) {
    uint2 a = residues[i];
    uint2 b = residues[phiCrtLength + i];
    uint2 c = residues[2 * phiCrtLength + i];
    bool outside = false;
    long2 x = phiCrtDecode(a.x, b.x, c.x, outside);
    long2 y = phiCrtDecode(a.y, b.y, c.y, outside);
    low[i] = long2(x.x, y.x);
    carry[i] = long2(x.y, y.y);
    if (outside) atomic_fetch_or_explicit(flag, 1u, memory_order_relaxed);
}

// The wrap at B^L multiplies by w, and w^2 = w-1.
inline long2 phiCrtWrap(long2 c) {
    return long2(-c.y, c.x + c.y);
}

kernel void carrySplit(device long2* low [[buffer(0)]],
                       device const long2* carry [[buffer(1)]],
                       device int2* extra [[buffer(2)]],
                       uint i [[thread_position_in_grid]]) {
    long2 incoming = carry[i ? i - 1 : phiCrtLength - 1];
    long2 sum = low[i] + (i ? incoming : phiCrtWrap(incoming));
    long2 high = (sum + (1L << 35)) >> 36;
    low[i] = sum - high * (1L << 36);
    extra[i] = int2(high);
}

kernel void carryFinish(device long2* low [[buffer(0)]],
                        device const int2* extra [[buffer(1)]],
                        device atomic_uint* flag [[buffer(2)]],
                        uint i [[thread_position_in_grid]]) {
    int2 last = extra[i ? i - 1 : phiCrtLength - 1];
    long2 incoming = long2(long(last.x), long(last.y));
    long2 result = low[i] + (i ? incoming : phiCrtWrap(incoming));
    low[i] = result;
    const long limit = (1L << 35) + (1L << 24);
    if (any(result < -limit) || any(result > limit)) {
        atomic_fetch_or_explicit(flag, 2u, memory_order_relaxed);
    }
}
