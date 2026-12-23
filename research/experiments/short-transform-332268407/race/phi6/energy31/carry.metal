#include <metal_stdlib>
using namespace metal;

constant uint phiCrtLength = 4718592u;
constant uint phiCrtSmall = 1670381567u;
constant uint phiCrtMiddle = 1840250879u;
constant uint phiCrtLarge = 1953497087u;

// With reciprocal=floor(2^32*k/p) and x<2^32, the quotient is exact
// or one low. The unsigned remainder is below 2*p < 2^32.
inline uint phiCrtMul(uint x, uint k, uint reciprocal, uint p) {
    uint r = x*k - mulhi(x, reciprocal)*p;
    return min(r, r-p);
}

// The input energy check bounds |C| strictly below the odd product P.
// Use the fields in increasing order so all three differences, biased
// by one modulus, lie in [0,2p). The multipliers are the corresponding
// modular inverses of the smaller primes.
inline long2 phiCrtDecode(uint x, uint y, uint z, uint parity, thread bool& outside) {
    uint t = phiCrtMul(y + phiCrtMiddle - x, 306708469u, 715827857u, phiCrtMiddle);
    uint u = phiCrtMul(z + phiCrtLarge - x, 1367447954u, 3006477092u, phiCrtLarge);
    uint v = phiCrtMul(u + phiCrtLarge - t, 1465122798u, 3221225434u, phiCrtLarge);

    // x + small*t + small*middle*v is in [0,P). Subtract P exactly
    // when the coefficient's parity calls for its negative lift.
    uint mismatch = (x ^ t ^ v ^ parity) & 1u;
    int lifted = int(v) - (mismatch ? int(phiCrtLarge) : 0);
    outside = outside || (lifted == -int(phiCrtLarge) && (x | t) == 0u);

    // small*middle = 715703039*2^32 + 784334849.
    // |tail| < 2^62 and |top| < 2^61, including the excluded -P.
    long tail = long(x) + long(phiCrtSmall)*t + 784334849L*lifted;
    long top = 715703039L*lifted + (tail >> 32);
    int digitHi = as_type<int>(uint(top) << 28) >> 28;
    long digit = as_type<long>(uint2(uint(tail), uint(digitHi)));
    return long2(digit, (top + 8) >> 4);
}

// Round digit + incoming to a balanced 36-bit digit. Even if incoming
// is a wrapped pair of first carries, |high| is at most 2,543,173.
inline long2 adjust(long2 digit, long2 incoming, thread long2& high) {
    long2 sum = digit + incoming;
    high = (sum + (1L << 35)) >> 36;
    return sum - high * (1L << 36);
}

inline long2 previous(long2 value) {
    return as_type<long2>(simd_shuffle_up(as_type<uint4>(value),ushort(1)));
}

inline void checkDigit(long2 value, device atomic_uint* flag) {
    const long limit = (1L << 35) + (1L << 24);
    if (any(value < -limit) || any(value > limit))
        atomic_fetch_or_explicit(flag,2u,memory_order_relaxed);
}

kernel void crtSplit(device const uint2* residues [[buffer(0)]],
                     device long2* low [[buffer(1)]],
                     device long2* carry [[buffer(2)]],
                     device atomic_uint* flag [[buffer(3)]],
                     device const long2* prior [[buffer(4)]],
                     uint i [[thread_position_in_grid]],
                     uint lane [[thread_index_in_simdgroup]]) {
    uint2 parity = 0u;
    if ((i & 1u) == 0u) {
        // Cross terms cancel mod 2. With W^2 = W-1 the diagonals
        // from d and d+L/2 contribute (x+y,y) and W*(u+v,v)=(v,u).
        uint d = i >> 1;
        uint2 a = uint2(prior[d]);
        uint2 b = uint2(prior[d + phiCrtLength/2]);
        parity = a ^ b.yx ^ uint2(a.y, 0u);
    }
    uint2 small = residues[2*phiCrtLength + i];
    uint2 middle = residues[phiCrtLength + i];
    uint2 large = residues[i];
    bool outside = false;
    long2 x = phiCrtDecode(small.x, middle.x, large.x, parity.x, outside);
    long2 y = phiCrtDecode(small.y, middle.y, large.y, parity.y, outside);
    if (outside) atomic_fetch_or_explicit(flag, 1u, memory_order_relaxed);
    // Use zero incoming carry in lane 0, and leave the boundary for
    // carryFinish. No subsequent lane past 1 depends on it.
    long2 first = long2(x.y,y.y);
    long2 incoming = previous(first);
    long2 second;
    long2 digit = adjust(long2(x.x,y.x),lane ? incoming : long2(0),second);
    long2 correction = previous(second);
    long2 result = digit + (lane ? correction : long2(0));
    checkDigit(result,flag);
    low[i] = result;
    if (lane==31) {
        carry[2*(i/32)] = first;
        carry[2*(i/32)+1] = second;
    }
}

// Multiplication by W at the wrap can double a coordinate's magnitude.
inline long2 phiCrtWrap(long2 c) {
    return long2(-c.y, c.x + c.y);
}

kernel void carryFinish(device long2* low [[buffer(0)]],
                        device const long2* carry [[buffer(1)]],
                        device atomic_uint* flag [[buffer(2)]],
                        uint group [[thread_position_in_grid]]) {
    uint i = group*32;
    uint prev = group ? group-1 : phiCrtLength/32-1;
    long2 first = carry[2*prev], second = carry[2*prev+1];
    long2 high;
    long2 a = adjust(low[i],group ? first : phiCrtWrap(first),high);
    a += group ? second : phiCrtWrap(second);
    long2 b = low[i+1] + high;
    checkDigit(a,flag);
    checkDigit(b,flag);
    low[i] = a;
    low[i+1] = b;
}
