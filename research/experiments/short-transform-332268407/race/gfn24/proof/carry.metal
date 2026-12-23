#include <metal_stdlib>
using namespace metal;

constant uint gfnCarryLength = 1u << 24;
constant int gfnRadix = 7 << 17;
constant int gfnDigitLimit = gfnRadix/2 + 25;
constant ulong gfnCoefficientLimit = 3531206947413950464ul;

// Reconstruct C = a1 + q1*t, with q1^(-1) = 21 mod q0.
// For d < 2*q0 the quotient floor(d/(3*2^25)) is floor(171*n/512)
// with n=d>>25 <= 126: 171/512 = 1/3 + 1/1536. Since q0-1=63*2^25,
// the unreduced difference is in [-42,q0-1], including uint wraparound.
inline long gfnCoefficient(uint a0, uint a1, uint parity) {
    const uint q0 = 2113929217u;
    const uint q1 = 2013265921u;
    uint d = a0 + q0 - a1;
    uint quotient = ((d >> 25)*171u) >> 9;
    uint t = 21u*d - quotient*q0;
    t = min(t, t + q0);

    // P=q0*q1 is odd and |C| <= L*D^2 < P. Subtracting P switches
    // parity, so exactly one lift agrees with the diagonal of the square.
    int lifted = int(t) - (((a1 ^ t ^ parity) & 1u) ? int(q0) : 0);
    return long(a1) + long(q1)*lifted;
}

// |C| = i + j*B + h*B^2. B=7*2^17 reduces both divisions to uint.
// The last subtraction recovers i < B exactly from the low 32 bits.
inline int3 gfnParts(long coefficient, thread uint& faults) {
    ulong magnitude = coefficient < 0 ? ulong(-coefficient) : ulong(coefficient);
    if (magnitude > gfnCoefficientLimit) faults |= 1u;
    uint h = uint(magnitude >> 34)/49u;
    ulong remainder = magnitude - (ulong(h*49u) << 34);
    uint j = uint(remainder >> 17)/7u;
    uint i = uint(remainder) - j*uint(gfnRadix);
    int3 parts = int3(i, j, h);
    return coefficient < 0 ? -parts : parts;
}

// |h| <= 4194761, so |m*(i+j+h)| <= 18089301 for m in {1,3}.
// Adding 24*B keeps the numerator positive even at the full CRT limit.
// Valid rounded carries have magnitude <= 20.
inline int gfnRoundedCarry(int value) {
    uint biased = uint(value + 24*gfnRadix + gfnRadix/2);
    return int((biased >> 17)/7u) - 24;
}

kernel void crtCarry(device const uint* residues [[buffer(0)]],
                     device const int* prior [[buffer(1)]],
                     device int* next [[buffer(2)]],
                     device long2* scratch [[buffer(3)]],
                     device atomic_uint* flags [[buffer(4)]],
                     constant uint& multiplier [[buffer(5)]],
                     uint index [[thread_position_in_grid]],
                     uint lane [[thread_index_in_simdgroup]]) {
    uint faults = 0;
    uint parity = 0;
    if ((index & 1u) == 0u) {
        // Modulo 2 the negacyclic sign disappears and cross terms cancel.
        uint d = index >> 1;
        int x = prior[d], y = prior[d + gfnCarryLength/2];
        parity = uint(x ^ y);
        if (min(x,y) < -gfnDigitLimit || max(x,y) > gfnDigitLimit) faults |= 4u;
    }
    if (index == 0 && multiplier != 1u && multiplier != 3u) faults |= 8u;
    long coefficient = gfnCoefficient(residues[index], residues[index + gfnCarryLength], parity);
    int3 part = gfnParts(coefficient, faults);

    // Lane 0 lacks both incoming parts, lane 1 lacks only h. Defer
    // their normalization to finish and send zero carries provisionally.
    int2 previous = simd_shuffle_up(part.yz, ushort(1));
    int twoBack = simd_shuffle_up(part.z, ushort(2));
    int total = part.x + (lane ? previous.x : 0) + (lane >= 2 ? twoBack : 0);
    total *= multiplier == 3u ? 3 : 1;
    int correction = lane >= 2 ? gfnRoundedCarry(total) : 0;
    int incoming = simd_shuffle_up(correction, ushort(1));
    int digit = total - correction*gfnRadix + (lane ? incoming : 0);
    next[index] = digit;
    if (lane == 31) {
        int4 boundary = int4(part.y, previous.y, part.z, correction);
        scratch[index >> 5] = as_type<long2>(boundary);
    }
    if (lane >= 2 && abs(digit) > gfnDigitLimit) faults |= 2u;
    if (faults) atomic_fetch_or_explicit(flags, faults, memory_order_relaxed);
}

kernel void finish(device const uint* residues [[buffer(0)]],
                   device const int* prior [[buffer(1)]],
                   device int* next [[buffer(2)]],
                   device long2* scratch [[buffer(3)]],
                   device atomic_uint* flags [[buffer(4)]],
                   constant uint& multiplier [[buffer(5)]],
                   uint group [[thread_position_in_grid]]) {
    // B^L = -1. At the first group all contributions from the last
    // group change sign, including its small rounded carry.
    uint previous = group ? group-1 : gfnCarryLength/32-1;
    int4 boundary = as_type<int4>(scratch[previous]);
    if (group == 0) boundary = -boundary;
    uint start = group*32;
    int m = multiplier == 3u ? 3 : 1;
    int x = next[start] + m*(boundary.x + boundary.y);
    int y = next[start+1] + m*boundary.z;
    int cx = gfnRoundedCarry(x), cy = gfnRoundedCarry(y);
    // Center first and then add the preceding carry. This leaves
    // |digit| <= B/2 + 20 = 458772 without a serial carry chain.
    int3 digits = int3(x - cx*gfnRadix + boundary.w,
                       y - cy*gfnRadix + cx,
                       next[start+2] + cy);
    next[start] = digits.x;
    next[start+1] = digits.y;
    next[start+2] = digits.z;
    if (any(abs(digits) > int3(gfnDigitLimit)))
        atomic_fetch_or_explicit(flags, 2u, memory_order_relaxed);
}
